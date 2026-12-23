// Exp068: combined window-activation criterion (rho margin + field-quality guard).
// 3D 16x16x16 xyz periodic field ladder m=16..79. Indicators per field:
// rho, relative residual m2, field dynamic range. Criteria A-D are scored
// against the ground truth (window var*cost < analog var*cost).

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

    std::cout << "Exp068: combined window-activation criterion (rho margin + field quality)\n";
    std::cout << "3D 16^3 xyz periodic field ladder"; 
    std::cout << ", window W=f [0.1,4], S=" << S << " x H=" << H << " histories per variant\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = g * g * g;
    const std::vector<int> ms = {16, 20, 24, 28, 32, 40, 49, 79};

    struct Row {
        int m = 0;
        double rho = 0.0, m2 = 0.0, dyn = 0.0;
        double vcA = 0.0, vcW = 0.0;
        bool helps = false;
    };
    std::vector<Row> rowsData;

    std::cout << "\n| m | rho | m2 (rel. residual) | dyn range | var*cost analog | var*cost window | ratio | helps? |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    int mPos = 16;
    for (int mm : ms) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        std::vector<std::vector<std::pair<int, double>>> rows;
        buildM2(m, f, rows);
        const double rho = rhoOfRows(rows, N);
        // relative residual metric and dynamic range of the field
        residual(m, f, R);
        double maxF = 0.0, minF = 1e300, m2 = 0.0;
        for (int i = 0; i < N; ++i) {
            maxF = std::max(maxF, f[i]);
            minF = std::min(minF, f[i]);
        }
        for (int i = 0; i < N; ++i) {
            m2 = std::max(m2, std::fabs(R[i]) / std::max(std::fabs(f[i]), 1e-9 * maxF));
        }
        const double dyn = minF / maxF;
        McOut an = runMc(m, f, f, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);
        McOut wi = runMc(m, f, f, S, H, baseSeed, alpha, beta, sx, sy, sz);
        Row row;
        row.m = mm;
        row.rho = rho;
        row.m2 = m2;
        row.dyn = dyn;
        row.vcA = an.sd * an.sd * an.cost;
        row.vcW = wi.sd * wi.sd * wi.cost;
        row.helps = row.vcW < row.vcA;
        rowsData.push_back(row);
        std::cout << "| " << mm << " | " << std::setprecision(4) << rho << " | "
                  << std::scientific << m2 << " | " << dyn << std::fixed << " | "
                  << std::scientific << row.vcA << " | " << row.vcW << std::fixed
                  << " | " << std::setprecision(3) << row.vcW / row.vcA << " | "
                  << (row.helps ? "yes" : "no") << " |\n";
    }

    std::cout << "\n=== criteria ===\n";
    struct Crit { std::string name; int id; };
    const std::vector<Crit> crits = {
        {"A: rho>0.90", 0},
        {"B: rho>0.90 & m>=1.25*m_pos", 1},
        {"C: rho>0.90 & m2<1", 2},
        {"D: rho>0.90 & dyn>1e-12", 3},
        {"E: rho>0.90 & m2<0.30", 4},
    };
    std::cout << "| criterion | activated at m | false pos | false neg | geomean regret |\n";
    std::cout << "|---|---|---|---|---|\n";
    for (const Crit& c : crits) {
        std::string act;
        int fp = 0, fn = 0;
        double logRegret = 0.0;
        int n = 0;
        for (const Row& r : rowsData) {
            bool decide = false;
            switch (c.id) {
                case 0: decide = r.rho > 0.90; break;
                case 1: decide = r.rho > 0.90 && r.m >= 1.25 * mPos; break;
                case 2: decide = r.rho > 0.90 && r.m2 < 1.0; break;
                case 3: decide = r.rho > 0.90 && r.dyn > 1e-12; break;
                case 4: decide = r.rho > 0.90 && r.m2 < 0.30; break;
            }
            if (decide) act += std::to_string(r.m) + " ";
            if (decide && !r.helps) ++fp;
            if (!decide && r.helps) ++fn;
            const double achieved = decide ? r.vcW : r.vcA;
            const double ideal = std::min(r.vcA, r.vcW);
            logRegret += std::log(achieved / ideal);
            ++n;
        }
        std::cout << "| " << c.name << " | " << act << "| " << fp << " | " << fn << " | "
                  << std::setprecision(3) << std::exp(logRegret / n) << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- helps? is the ground truth from 50k-history var*cost (analog vs window).\n";
    std::cout << "- m2 = max_i |r_i| / max(|f_i|, 1e-9*max f); dyn range = min f / max f.\n";
    std::cout << "- regret = achieved var*cost / best available var*cost for that field;\n";
    std::cout << "  the geomean over fields summarizes a criterion (1.0 = perfect).\n";
    std::cout << "- the window uses W=f, scale-free via f at the source.\n";
    return 0;
}
