// Exp067: how the RR/splitting window benefit depends on rho.
// 3D 16x16x16 xyz periodic, fields along the zero-start Jacobi ladder
// m = 16,20,24,28,32,40,49,79. For each field: rho (converged), analog and
// windowed MC (W=f, [0.1,4], S=5 x H=10k), var*cost ratio.
// The rho-margin activation threshold 0.93 (Exp066) is checked against the
// empirical crossover where var*cost(window)/var*cost(analog) crosses 1.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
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
// xyz periodic; the +x move from x=gx scores.
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) nx = m.gx; else if (nx > m.gx) nx = 1;
    if (ny < 1) ny = m.gy; else if (ny > m.gy) ny = 1;
    if (nz < 1) nz = m.gz; else if (nz > m.gz) nz = 1;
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

static void buildM2(const Model& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double imp[6];
                for (int d = 0; d < dirs; ++d) {
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    int rx = (nx < 1) ? m.gx : (nx > m.gx ? 1 : nx);
                    int ry = (ny < 1) ? m.gy : (ny > m.gy ? 1 : ny);
                    int rz = (nz < 1) ? m.gz : (nz > m.gz ? 1 : nz);
                    if (d == 1 && x == m.gx) imp[d] = 1.0;
                    else imp[d] = std::max(F[nodeIndex(m, rx, ry, rz)], 0.0);
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    nx = (nx < 1) ? m.gx : (nx > m.gx ? 1 : nx);
                    ny = (ny < 1) ? m.gy : (ny > m.gy ? 1 : ny);
                    nz = (nz < 1) ? m.gz : (nz > m.gz ? 1 : nz);
                    if (d == 1 && x == m.gx) continue;  // exit: rhs only
                    rows[i].push_back(
                        {static_cast<int>(nodeIndex(m, nx, ny, nz)), fac * fac / q});
                }
            }
}

static double rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                        int N) {
    std::vector<long double> x(N, 1.0L), y(N, 0.0L);
    double rho = 0.0;
    for (int it = 0; it < 40000; ++it) {
        for (int i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
            y[i] = sum;
        }
        long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
        bool any = false;
        for (int i = 0; i < N; ++i) {
            if (!(x[i] > 0.0L)) continue;
            long double r = y[i] / x[i];
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            any = true;
        }
        rho = static_cast<double>(hi);
        if (any && (hi - lo) <= 1e-9L * hi) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0L)) break;
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) break;
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    return rho;
}

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I,
                          const std::vector<double>& W, double wRef,
                          double alpha, double beta, int sx, int sy, int sz) {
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

struct McOut { double mean = 0.0, sd = 0.0, maxW = 0.0, cost = 0.0; };

static McOut runMc(const Model& m, const std::vector<double>& F,
                   const std::vector<double>& W, int S, long long H,
                   std::uint64_t seedBase, double alpha, double beta,
                   int sx, int sy, int sz) {
    McOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    double maxW = 0.0;
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            const double wRef = W[nodeIndex(m, sx, sy, sz)];
            WalkOut wo = runHistory(rng, m, F, W, wRef, alpha, beta, sx, sy, sz);
            cost += wo.cost;
            maxW = std::max(maxW, wo.score);
            ++n;
            long double d = static_cast<long double>(wo.score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(wo.score) - mean);
        }
    }
    const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.mean = static_cast<double>(mean);
    out.sd = std::sqrt(static_cast<double>(varS));
    out.maxW = maxW;
    out.cost = static_cast<double>(cost) / n;
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2, sz = g / 2;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp067: window benefit vs rho (3D 16^3 xyz periodic field ladder)\n";
    std::cout << "window W=f [0.1,4]; S=" << S << " x H=" << H << " histories per variant\n";
    std::cout << "activation claim (Exp066): window helps iff rho > 0.93\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = g * g * g;
    const std::vector<int> ms = {16, 20, 24, 28, 32, 40, 49, 79};

    std::cout << "\n| m | rho | maxW/T (analog) | var*cost analog | var*cost window | ratio | window helps? |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    double firstHelp = -1.0, lastNoHelp = -1.0;
    for (int mm : ms) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        std::vector<std::vector<std::pair<int, double>>> rows;
        buildM2(m, f, rows);
        const double rho = rhoOfRows(rows, N);

        // scale for the window: f at the source
        McOut an = runMc(m, f, f, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);
        McOut wi = runMc(m, f, f, S, H, baseSeed, alpha, beta, sx, sy, sz);
        const double vcA = an.sd * an.sd * an.cost;
        const double vcW = wi.sd * wi.sd * wi.cost;
        const double ratio = vcW / vcA;
        const bool helps = ratio < 1.0;
        if (helps) firstHelp = (firstHelp < 0.0) ? rho : std::max(firstHelp, rho);
        else lastNoHelp = std::max(lastNoHelp, rho);
        std::cout << "| " << mm << " | " << std::setprecision(4) << rho << " | "
                  << std::scientific << an.maxW / an.mean << std::fixed << " | ";
        std::cout << std::scientific << vcA << " | " << vcW << " | " << std::fixed
                  << std::setprecision(3) << ratio << " | " << (helps ? "yes" : "no") << " |\n";
    }
    std::cout << "\ncrossover: largest rho where the window does NOT help = "
              << std::setprecision(4) << lastNoHelp
              << ", smallest rho where it helps = " << firstHelp << "\n";
    std::cout << "activation threshold 0.93 is consistent if lastNoHelp < 0.93 < firstHelp.\n";

    std::cout << "\n=== notes ===\n";
    std::cout << "- the window uses W=f (the field at the same m), scale-free via f at the source.\n";
    std::cout << "- var*cost = sample variance x mean particle steps per history.\n";
    std::cout << "- maxW/T column divides the analog max weight by the analog sample mean (~T_ref).\n";
    return 0;
}
