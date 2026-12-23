// Exp075: H-dependence of heavy-tail indicators on divergent fields.
// 3D 16x16x16 xyz periodic, point source, fields m=16 (rho=1.147),
// m=20 (rho=1.009) and m=24 (rho=0.9465, finite reference).
// For each field: MC at H=10k and H=40k (nested), S=5:
// relvar = Var/mean^2, maxW/T_ref, q99.9/T_ref.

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

static std::vector<double> solveLinear(int N, std::vector<double> A, std::vector<double> b) {
    auto at = [&](int i, int j) -> double& { return A[static_cast<size_t>(i) * N + j]; };
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(at(col, col));
        for (int r = col + 1; r < N; ++r) {
            double v = std::fabs(at(r, col));
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) {
            for (int c = col; c < N; ++c) std::swap(at(piv, c), at(col, c));
            std::swap(b[piv], b[col]);
        }
        double diag = at(col, col);
        if (std::fabs(diag) < 1e-15) continue;
        for (int r = col + 1; r < N; ++r) {
            double factor = at(r, col) / diag;
            if (factor == 0.0) continue;
            for (int c = col; c < N; ++c) at(r, c) -= factor * at(col, c);
            b[r] -= factor * b[col];
        }
    }
    std::vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < N; ++j) sum -= at(i, j) * x[j];
        if (std::fabs(at(i, i)) > 1e-15) x[i] = sum / at(i, i);
    }
    return x;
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
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
    rhs.assign(N, 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double imp[6];
                int st[6];
                long long dst[6];
                for (int d = 0; d < dirs; ++d) {
                    dst[d] = 0;
                    st[d] = stepResolve(m, x, y, z, d, dst[d]);
                    if (st[d] == 1) imp[d] = std::max(F[dst[d]], 0.0);
                    else if (st[d] == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    const double coeff = fac * fac / q;
                    if (st[d] == 0) rhs[i] += coeff;
                    else if (st[d] == 1) rows[i].push_back({static_cast<int>(dst[d]), coeff});
                }
            }
}

// Full rho with certified bounds (gap <= 1e-9).
static void rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                      int N, double& rhoLow, double& rhoHigh) {
    std::vector<long double> x(N, 1.0L), y(N, 0.0L);
    rhoLow = 0.0;
    rhoHigh = 0.0;
    for (int it = 0; it < 60000; ++it) {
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
        if (!any) break;
        rhoLow = static_cast<double>(lo);
        rhoHigh = static_cast<double>(hi);
        if ((hi - lo) <= 1e-9L * hi) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0L)) break;
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) break;
        for (long double& v : x) v = std::fabs(v) / nm;
    }
}

struct TailStats {
    double mean = 0.0, relvar = 0.0, maxW = 0.0, q999 = 0.0;
};

static TailStats tailMc(const Model& m, const std::vector<double>& F,
                        int S, long long H, std::uint64_t seedBase,
                        int sx, int sy, int sz) {
    TailStats out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0;
    std::vector<double> ws;
    ws.reserve(static_cast<size_t>(S * H));
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            // analog walk
            std::uniform_real_distribution<double> U(0.0, 1.0);
            int x = sx, y = sy, z = sz;
            double w = 1.0;
            double score = 0.0;
            while (true) {
                w *= m.s(x, y);
                double imp[6];
                int st[6];
                long long dst[6];
                for (int d = 0; d < m.dirs; ++d) {
                    dst[d] = 0;
                    st[d] = stepResolve(m, x, y, z, d, dst[d]);
                    if (st[d] == 1) imp[d] = F[dst[d]];
                    else if (st[d] == 0) imp[d] = 1.0;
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
                if (st[dir] == 0) { score = w; break; }
                if (st[dir] == -1) break;
                x = static_cast<int>(dst[dir] % m.gx) + 1;
                y = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
                z = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            }
            ws.push_back(score);
            ++n;
            long double d = static_cast<long double>(score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(score) - mean);
        }
    }
    std::sort(ws.begin(), ws.end());
    out.mean = static_cast<double>(mean);
    const long double var = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.relvar = static_cast<double>(var) / (out.mean * out.mean);
    out.maxW = ws.back();
    out.q999 = ws[static_cast<size_t>(0.999 * (ws.size() - 1))];
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    std::cout << "Exp075: H-dependence of heavy-tail indicators on divergent fields\n";
    std::cout << "3D 16x16x16 xyz periodic, point source, H=10k vs 40k (nested), S=" << S
              << "\nrelvar = Var/mean^2 (E[W^2]/T^2 - 1 + 1 at convergence); maxW and q99.9 divided by T_ref\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = static_cast<int>(m.size());

    // exact adjoint T (dense) for T_ref
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int z = 1; z <= g; ++z)
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = nodeIndex(m, x, y, z);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                for (int d = 0; d < 6; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) atT(i, static_cast<int>(o)) -= si / 6.0;
                    else if (st == 0) bvec[i] += si / 6.0;
                }
            }
    std::vector<double> T = solveLinear(N, AT, bvec);
    const double tRef = T[nodeIndex(m, sx, sy, sz)];

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef << std::fixed
              << "\n\n| m | rho | H | relvar | relvar 40k/10k | maxW/T_ref | q99.9/T_ref |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    for (int mm : {16, 20, 24}) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        std::vector<std::vector<std::pair<int, double>>> rows;
        std::vector<double> rhs;
        buildM2(m, f, rows, rhs);
        double rhoLow = 0.0, rhoHigh = 0.0;
        rhoOfRows(rows, N, rhoLow, rhoHigh);
        // theoretical relvar for finite fields: E[W^2]/T^2 = 1 + var/T^2
        double relvarTh = std::numeric_limits<double>::infinity();
        if (rhoLow < 1.0) {
            std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
            for (int i = 0; i < N; ++i) {
                A2[static_cast<size_t>(i) * N + i] = 1.0;
                for (const auto& pr : rows[i])
                    A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
            }
            std::vector<double> u = solveLinear(N, A2, rhs);
            relvarTh = u[nodeIndex(m, sx, sy, sz)] / (tRef * tRef);
        }
        TailStats t1 = tailMc(m, f, S, 10000, baseSeed, sx, sy, sz);
        TailStats t4 = tailMc(m, f, S, 40000, baseSeed, sx, sy, sz);
        for (int hi = 0; hi < 2; ++hi) {
            const TailStats& t = (hi == 0) ? t1 : t4;
            std::cout << "| " << mm << " | " << std::setprecision(4) << rhoHigh << " | "
                      << ((hi == 0) ? "10k" : "40k") << " | " << std::scientific
                      << std::setprecision(3) << t.relvar << std::fixed << " | ";
            if (hi == 0) std::cout << "-";
            else std::cout << std::setprecision(3) << t4.relvar / t1.relvar;
            std::cout << " | " << std::scientific << std::setprecision(3) << t.maxW / tRef
                      << " | " << t.q999 / tRef << std::fixed << " |\n";
        }
        std::cout << "  (m=" << mm << ": theoretical relvar = ";
        if (std::isfinite(relvarTh)) std::cout << std::setprecision(4) << relvarTh;
        else std::cout << "inf (rho>=1)";
        std::cout << ")\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- relvar for a finite field converges to E[W^2]/T^2; for a divergent field it\n";
    std::cout << "  keeps growing with H.\n";
    std::cout << "- maxW and q99.9 are heavy-tail statistics and grow with H even for finite fields.\n";
    return 0;
}
