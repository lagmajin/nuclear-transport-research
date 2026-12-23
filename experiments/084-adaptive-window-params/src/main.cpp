// Exp084: adapting the RR/splitting window from the stop field's weight
// statistics. Fixed windows [0.1,4] / [0.1,2] / [0.1,1] vs rules derived from
// the analog run: R1 beta = max(1, maxW/T_ref / 16), R2 beta = q99.9/T_ref
// (alpha = 0.1 in all cases). Fields: 3D periodic m_cert=24, 2D 64x64
// m_cert=157, 2D 32x32 line source aScale=2 m_cert=63.
// Metric: var*cost vs the analog baseline (S=5 x H=10k per variant).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dim = 3;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    double aScale = 1.0;
    bool px = false, py = false, pz = false;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        aa *= aScale;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) { if (m.px) nx = m.gx; else return -1; }
    else if (nx > m.gx) { if (m.px) nx = 1; else return -1; }
    if (ny < 1) { if (m.py) ny = m.gy; else return -1; }
    else if (ny > m.gy) { if (m.py) ny = 1; else return -1; }
    if (nz < 1) { if (m.pz) nz = m.gz; else return -1; }
    else if (nz > m.gz) { if (m.pz) nz = 1; else return -1; }
    outIdx = nodeIndex(m, nx, ny, nz);
    return 1;
}

static void residual(const Model& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    const int dirs = m.dirs;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double sum = 0.0;
                for (int d = 0; d < dirs; ++d) {
                    long long o = 0;
                    if (stepResolve(m, x, y, z, d, o) == 1) sum += f[o];
                }
                const double si = m.s(x, y);
                const double bi = (x == m.gx) ? si / dirs : 0.0;
                R[i] = (f[i] - (si / dirs) * sum) - bi;
            }
}
static void jacobiStep(const Model& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I, const std::vector<double>& W,
                          double wRef, double alpha, double beta, int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, sz, 1.0});
    WalkOut out;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            ++out.cost;
            double w = p.w * m.s(p.x, p.y);
            double imp[6];
            int stt[6];
            long long dst[6];
            for (int d = 0; d < m.dirs; ++d) {
                dst[d] = 0;
                stt[d] = stepResolve(m, p.x, p.y, p.z, d, dst[d]);
                if (stt[d] == 1) imp[d] = I[dst[d]];
                else if (stt[d] == 0) imp[d] = 1.0;
                else imp[d] = 0.0;
            }
            double sumI = 0.0;
            for (int d = 0; d < m.dirs; ++d) {
                if (imp[d] < 0.0) imp[d] = 0.0;
                sumI += imp[d];
            }
            int dir = m.dirs - 1;
            double q = 1.0 / m.dirs;
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * m.dirs);
                if (dir > m.dirs - 1) dir = m.dirs - 1;
                q = 1.0 / m.dirs;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                for (int d = 0; d < m.dirs; ++d) {
                    cum += imp[d];
                    if (r < cum) { dir = d; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
            }
            w *= (1.0 / m.dirs) / q;
            if (stt[dir] == 0) { out.score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * W[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k)
                            st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

struct McOut { double sd = 0.0, cost = 0.0, vc = 0.0, maxW = 0.0, q999 = 0.0, mean = 0.0; };

static McOut runMc(const Model& m, const std::vector<double>& F, const std::vector<int>& src,
                   int S, long long H, std::uint64_t seedBase, double alpha, double beta) {
    McOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    std::vector<double> ws;
    ws.reserve(static_cast<size_t>(S * H));
    std::uniform_int_distribution<int> pickSrc(0, static_cast<int>(src.size()) - 1);
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            const int start = src[pickSrc(rng)];
            const double wRef = F[start];
            WalkOut wo = runHistory(rng, m, F, F, wRef, alpha, beta,
                                    start % m.gx + 1, (start / m.gx) % m.gy + 1,
                                    start / (m.gx * m.gy) + 1);
            cost += wo.cost;
            ws.push_back(wo.score);
            ++n;
            long double d = static_cast<long double>(wo.score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(wo.score) - mean);
        }
    }
    std::sort(ws.begin(), ws.end());
    const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.sd = std::sqrt(static_cast<double>(varS));
    out.cost = static_cast<double>(cost) / n;
    out.vc = static_cast<double>(varS) * out.cost;
    out.mean = static_cast<double>(mean);
    out.maxW = ws.back();
    out.q999 = ws[static_cast<size_t>(0.999 * (ws.size() - 1))];
    return out;
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp084: adapting the window from the stop field's weight statistics\n";
    std::cout << "fixed [0.1,4]/[0.1,2]/[0.1,1] vs R1 beta=max(2,frac(maxW)/8), R2 beta=frac(q99.9) (alpha=0.1)\n";
    std::cout << "S=" << S << " x H=" << H << " histories per variant\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case {
        std::string name;
        int dim, gx, gy, gz, bx, mCert;
        bool periodic, lineSrc;
        double aScale;
    };
    const std::vector<Case> cases = {
        {"3D 16^3 xyz periodic", 3, 16, 16, 16, 10, 24, true, false, 1.0},
        {"2D 64x64", 2, 64, 64, 1, 40, 157, false, false, 1.0},
        {"2D 32x32 line src aScale=2", 2, 32, 32, 1, 20, 63, false, true, 2.0},
    };

    for (const Case& c : cases) {
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.aScale = c.aScale;
        m.px = c.periodic; m.py = c.periodic; m.pz = c.periodic;
        const int N = static_cast<int>(m.size());

        std::vector<int> src;
        if (c.lineSrc) { for (int y = 8; y <= 24; ++y) src.push_back(nodeIndex(m, 1, y, 1)); }
        else src.push_back(nodeIndex(m, c.gx / 2, c.gy / 2, (c.dim == 3) ? c.gz / 2 : 1));

        std::vector<double> F(N, 0.0), R(N, 0.0);
        for (int k = 0; k < c.mCert; ++k) jacobiStep(m, F, R);

        McOut an = runMc(m, F, src, S, H, baseSeed, 0.0, 0.0);
        struct Var { std::string name; double alpha, beta; };
        std::vector<Var> vars = {
            {"[0.1,4] (baseline)", 0.1, 4.0},
            {"[0.1,2]", 0.1, 2.0},
            {"[0.1,1]", 0.1, 1.0},
            {"R1 maxW/8", 0.1, std::max(2.0, (an.maxW / an.mean) / 8.0)},
            {"R2 q99.9", 0.1, an.q999 / an.mean},
        };

        std::cout << "\n=== " << c.name << " (N=" << N << ", m_cert=" << c.mCert
                  << ", analog maxW=" << std::scientific << std::setprecision(3) << an.maxW
                  << ", q99.9=" << an.q999 << std::fixed << ") ===\n";
        std::cout << "| window | alpha | beta | maxW | mean cost | var*cost | vs analog |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        for (const Var& v : vars) {
            McOut o = runMc(m, F, src, S, H, baseSeed, v.alpha, v.beta);
            std::cout << "| " << v.name << " | " << v.alpha << " | " << std::scientific
                      << std::setprecision(3) << v.beta << std::fixed << " | " << o.maxW
                      << " | " << std::setprecision(1) << o.cost << " | " << std::scientific
                      << o.vc << std::fixed << " | " << std::setprecision(3)
                      << o.vc / an.vc << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- R1 and R2 choose beta from the analog run of the same field, in units of the\n";
    std::cout << "  sample mean (frac(maxW)=maxW/T_ref, frac(q99.9)=q99.9/T_ref); alpha stays 0.1.\n";
    std::cout << "- var*cost is the sample variance times mean particle steps per history;\n";
    std::cout << "  'vs analog' < 1 means the window improves efficiency.\n";
    return 0;
}
