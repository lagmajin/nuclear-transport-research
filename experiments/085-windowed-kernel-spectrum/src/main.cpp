// Exp085: second-moment operator of the windowed (RR/splitting) walk.
// 3D 16x16x16 xyz periodic, point source. State (node, w') with
// w' = w*f(pos)/f(src) discretized in log bins over [alpha,beta]=[0.1,4].
// One step to j multiplies w' by c_w*f(j)/f(i) (c_w=(s/dirs)/q); the window
// then acts: split -> n copies of w/n (second-moment factor 1/n),
// RR -> survive p=w'/alpha with weight /p (factor 1/p). The spectral radius
// of this operator decides whether the windowed estimator has finite variance.
// Compared with the analog rho(M2) and with the MC relvar of Exp076.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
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

struct Edge {
    int j = -1;          // target node, -1 = exit
    double m2 = 0.0;     // (s/dirs)^2 / q  (second-moment coefficient)
    double logRatio = 0.0;  // log(c_w * f(j)/f(i)), c_w = (s/dirs)/q
};

struct OpResult {
    double rho = 0.0;
    double uSrcOverT2 = 0.0;  // E[W^2]/T^2 at the source (if rho<1)
    int iters = 0;
};

// Builds and power-iterates the windowed second-moment operator on
// (node, log-weight bin). Returns rho and, if rho<1, E[W^2]/T^2 at the source.
static OpResult windowedRho(const Model& m, const std::vector<double>& F,
                            int nb, double tRef, int sx, int sy, int sz) {
    const long long N = m.size();
    const int dirs = m.dirs;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), logBeta = std::log(beta);
    const double span = logBeta - logAlpha;

    std::vector<Edge> edges(static_cast<size_t>(N) * dirs);
    std::vector<double> rhs(N, 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                const double si = m.s(x, y);
                const double fac = si / dirs;
                double imp[6];
                for (int d = 0; d < dirs; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    imp[d] = (st == 1) ? std::max(F[o], 0.0) : ((st == 0) ? 1.0 : 0.0);
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                for (int d = 0; d < dirs; ++d) {
                    Edge& e = edges[static_cast<size_t>(i) * dirs + d];
                    e.j = -1;
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    const double m2 = (fac * fac) / q;
                    if (st == 0) {
                        rhs[i] += m2;
                        continue;
                    }
                    e.j = static_cast<int>(o);
                    e.m2 = m2;
                    e.logRatio = std::log(fac / q) + std::log(std::max(F[o], 1e-300)) -
                                 std::log(std::max(F[i], 1e-300));
                }
            }

    std::vector<double> logW(nb), gW(nb);
    for (int b = 0; b < nb; ++b) {
        logW[b] = logAlpha + span * b / (nb - 1);
        const double w = std::exp(logW[b]);
        if (w > beta) gW[b] = 1.0 / std::ceil(w / beta);
        else if (w < alpha) gW[b] = alpha / w;
        else gW[b] = 1.0;
    }
    auto binOf = [&](double lw) {
        int b = static_cast<int>(std::llround((lw - logAlpha) / span * (nb - 1)));
        return std::min(std::max(b, 0), nb - 1);
    };

    const size_t D = static_cast<size_t>(N) * nb;
    std::vector<double> x(D, 1.0), y(D, 0.0);
    OpResult out;
    double rho = 0.0;
    for (int it = 0; it < 3000; ++it) {
        std::fill(y.begin(), y.end(), 0.0);
        for (long long i = 0; i < N; ++i)
            for (int b = 0; b < nb; ++b) {
                const double v = x[i * nb + b];
                if (v == 0.0) continue;
                for (int d = 0; d < dirs; ++d) {
                    const Edge& e = edges[static_cast<size_t>(i) * dirs + d];
                    if (e.j < 0) continue;
                    const double lw = logW[b] + e.logRatio;
                    const int tb = binOf(lw);
                    y[e.j * nb + tb] += e.m2 * gW[tb] * v;
                }
            }
        double mx = 0.0;
        for (double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0)) break;
        for (size_t k = 0; k < D; ++k) x[k] = y[k] / mx;
        out.iters = it + 1;
        if (std::fabs(mx - rho) <= 1e-10 * mx) { rho = mx; break; }
        rho = mx;
    }
    out.rho = rho;
    if (rho < 1.0) {
        // solve u = A u + rhs by Neumann iteration, then read the source bin
        std::vector<double> u(D, 0.0), uu(D, 0.0);
        for (int it = 0; it < 20000; ++it) {
            std::fill(uu.begin(), uu.end(), 0.0);
            for (long long i = 0; i < N; ++i)
                for (int b = 0; b < nb; ++b) {
                    const double v = u[i * nb + b];
                    if (v == 0.0) continue;
                    for (int d = 0; d < dirs; ++d) {
                        const Edge& e = edges[static_cast<size_t>(i) * dirs + d];
                        if (e.j < 0) continue;
                        const double lw = logW[b] + e.logRatio;
                        const int tb = binOf(lw);
                        uu[e.j * nb + tb] += e.m2 * gW[tb] * v;
                    }
                }
            for (long long i = 0; i < N; ++i)
                for (int b = 0; b < nb; ++b) uu[i * nb + b] += rhs[i];
            double diff = 0.0;
            for (size_t k = 0; k < D; ++k) diff = std::max(diff, std::fabs(uu[k] - u[k]));
            u.swap(uu);
            if (diff <= 1e-10 * std::max(1.0, rho)) break;
        }
        const long long src = nodeIndex(m, sx, sy, sz);
        const int sb = binOf(0.0);  // w'=1 at the source
        out.uSrcOverT2 = u[src * nb + sb] / (tRef * tRef);
    }
    return out;
}

int main() {
    const int g = 16;
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    std::cout << "Exp085: second-moment operator of the windowed (RR/splitting) walk\n";
    std::cout << "3D 16x16x16 xyz periodic, window W=f [0.1,4], state (node, log w' bin)\n";
    std::cout << "E[W^2] finite iff rho_window < 1; analog rho(M2) for reference\n";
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
    // solve T via dense elimination (reuse the repo's naive solver)
    auto solveLinear = [&](int n, std::vector<double> A, std::vector<double> b) {
        auto at = [&](int i, int j) -> double& { return A[static_cast<size_t>(i) * n + j]; };
        for (int col = 0; col < n; ++col) {
            int piv = col;
            double best = std::fabs(at(col, col));
            for (int r = col + 1; r < n; ++r) {
                double v = std::fabs(at(r, col));
                if (v > best) { best = v; piv = r; }
            }
            if (piv != col) {
                for (int c = col; c < n; ++c) std::swap(at(piv, c), at(col, c));
                std::swap(b[piv], b[col]);
            }
            double diag = at(col, col);
            if (std::fabs(diag) < 1e-15) continue;
            for (int r = col + 1; r < n; ++r) {
                double factor = at(r, col) / diag;
                if (factor == 0.0) continue;
                for (int c = col; c < n; ++c) at(r, c) -= factor * at(col, c);
                b[r] -= factor * b[col];
            }
        }
        std::vector<double> xx(n, 0.0);
        for (int i = n - 1; i >= 0; --i) {
            double sum = b[i];
            for (int j = i + 1; j < n; ++j) sum -= at(i, j) * xx[j];
            if (std::fabs(at(i, i)) > 1e-15) xx[i] = sum / at(i, i);
        }
        return xx;
    };
    std::vector<double> T = solveLinear(N, AT, bvec);
    const double tRef = T[nodeIndex(m, sx, sy, sz)];

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef << std::fixed
              << "\n\n| m | rho analog | nb | rho window | iters | E[W^2]/T^2 (window) | MC relvar Exp076 (1+relvar) |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    const std::vector<std::pair<int, double>> refs = {{16, 1.1474}, {20, 1.0087}, {24, 0.9465}};
    const std::vector<double> mcRelvar = {0.0, 1.161, 0.499};  // Exp076 (window, at 160k / 40k / 40k)
    int ri = 0;
    for (const auto& [mm, rhoRef] : refs) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        for (int nb : {32, 64}) {
            OpResult res = windowedRho(m, f, nb, tRef, sx, sy, sz);
            std::cout << "| " << mm << " | " << std::setprecision(4) << rhoRef << " | " << nb
                      << " | " << res.rho << " | " << res.iters << " | " << std::scientific
                      << std::setprecision(3) << res.uSrcOverT2 << std::fixed << " | ";
            if (ri < static_cast<int>(mcRelvar.size()) && mcRelvar[ri] > 0.0)
                std::cout << std::setprecision(3) << 1.0 + mcRelvar[ri];
            else
                std::cout << "-";
            std::cout << " |\n";
        }
        ++ri;
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the operator acts on (node, w') with w' = w*f(pos)/f(src) binned in log\n";
    std::cout << "  space over [0.1,4]; split and RR factors are 1/n and alpha/w'.\n";
    std::cout << "- rho window < 1 would prove finite second moment for the windowed walk\n";
    std::cout << "  (the binning makes this a numerical approximation, checked by nb=32 vs 64).\n";
    std::cout << "- MC relvar values are from Exp076 (window, 1+relvar = E[W^2]/T^2 estimate).\n";
    return 0;
}
