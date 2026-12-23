// Exp086: validation of the windowed second-moment operator on a small dense
// case. 1D chain of 8 nodes, nb=4 log bins over [0.1,4] -> 32 states.
// Three independent checks:
//  1) construction: with the window disabled the node-marginal of A equals M2;
//  2) rho: power iteration with Collatz-Wielandt bounds (certificate);
//  3) E[W^2]/T^2: direct dense solve (I-A)u=rhs vs MC of the windowed walk.
// This resolves whether the Exp085 rho vs u contradiction was a numerical
// convergence artifact.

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

struct Model1 {
    int gx = 8;
    int bx = 5;
    double b = 0.15;
    double a(int x) const { return 0.10 + ((x == bx) ? b : 0.0); }
    double s(int x) const { return 1.0 - a(x); }
};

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

struct Edge {
    int j = -1;            // target node, -1 = exit or lost
    bool exit = false;
    double m2 = 0.0;
    double logRatio = 0.0;
};

// Builds the dense windowed second-moment operator (N*nb x N*nb) and rhs.
// window=false sets g=1 (pure M2 lifted to the fiber).
static void buildOperator(const Model1& m, const std::vector<double>& F, int nb,
                          bool window, std::vector<double>& A, std::vector<double>& rhs,
                          int& N) {
    N = m.gx;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), logBeta = std::log(beta);
    const double span = logBeta - logAlpha;
    std::vector<double> logW(nb);
    for (int b = 0; b < nb; ++b) logW[b] = logAlpha + span * b / (nb - 1);
    auto binOf = [&](double lw) {
        int b = static_cast<int>(std::llround((lw - logAlpha) / span * (nb - 1)));
        return std::min(std::max(b, 0), nb - 1);
    };
    std::vector<Edge> edges(static_cast<size_t>(N) * 2);
    rhs.assign(N, 0.0);
    int srcNode = N / 2;
    for (int i = 0; i < N; ++i) {
        const double si = m.s(i + 1);
        const double fac = si / 2.0;
        double imp[2];
        for (int d = 0; d < 2; ++d) {
            if (d == 0) imp[0] = (i == 0) ? 0.0 : std::max(F[i - 1], 0.0);
            else imp[1] = (i == N - 1) ? 1.0 : std::max(F[i + 1], 0.0);
        }
        const double sumI = imp[0] + imp[1];
        for (int d = 0; d < 2; ++d) {
            Edge& e = edges[static_cast<size_t>(i) * 2 + d];
            e.j = -1;
            if (imp[d] <= 0.0) continue;
            const double q = (sumI > 0.0) ? imp[d] / sumI : 0.5;
            const double m2 = (fac * fac) / q;
            if (d == 1 && i == N - 1) {
                e.exit = true;
                rhs[i] += m2;
                continue;
            }
            const int j = (d == 0) ? i - 1 : i + 1;
            if (j < 0) continue;  // lost with score 0
            e.j = j;
            e.m2 = m2;
            e.logRatio = std::log(fac / q) + std::log(std::max(F[j], 1e-300)) -
                         std::log(std::max(F[i], 1e-300));
        }
    }
    // The exit term in the state equation is w^2 * m2_exit, with the absolute
    // weight w = w' * f(src)/f(i) implied by the bin.
    std::vector<double> rhsState(static_cast<size_t>(N) * nb, 0.0);
    for (int i = 0; i < N; ++i)
        for (int b = 0; b < nb; ++b) {
            const double wAbs = std::exp(logW[b]) * F[srcNode] / std::max(F[i], 1e-300);
            rhsState[static_cast<size_t>(i) * nb + b] = wAbs * wAbs * rhs[i];
        }
    const size_t D = static_cast<size_t>(N) * nb;
    A.assign(D * D, 0.0);
    auto at = [&](size_t r, size_t c) -> double& { return A[r * D + c]; };
    for (int i = 0; i < N; ++i)
        for (int b = 0; b < nb; ++b) {
            const size_t r = static_cast<size_t>(i) * nb + b;
            for (int d = 0; d < 2; ++d) {
                const Edge& e = edges[static_cast<size_t>(i) * 2 + d];
                if (e.j < 0) continue;
                const double lw = logW[b] + e.logRatio;
                const double wp = std::exp(lw);
                double g = 1.0, wpp = wp;
                if (window && wp > beta) {
                    int ns = static_cast<int>(std::ceil(wp / beta));
                    if (ns > 64) ns = 64;
                    g = 1.0 / ns;
                    wpp = wp / ns;
                } else if (window && wp < alpha) {
                    const double ps = wp / alpha;
                    g = 1.0 / ps;   // second-moment factor of the RR
                    wpp = alpha;
                }
                const int tb = binOf(std::log(wpp));
                at(r, static_cast<size_t>(e.j) * nb + tb) += e.m2 * g;
            }
        }
    rhs = rhsState;
}

// Power iteration on a dense matrix with Collatz-Wielandt bounds.
static void denseRho(const std::vector<double>& A, int D, double& lo, double& hi) {
    std::vector<double> x(D, 1.0), y(D, 0.0);
    lo = 0.0;
    hi = 0.0;
    for (int it = 0; it < 20000; ++it) {
        for (int i = 0; i < D; ++i) {
            double sum = 0.0;
            for (int j = 0; j < D; ++j) sum += A[static_cast<size_t>(i) * D + j] * x[j];
            y[i] = sum;
        }
        double l = std::numeric_limits<double>::infinity(), h = 0.0;
        for (int i = 0; i < D; ++i) {
            if (!(x[i] > 0.0)) continue;
            const double r = y[i] / x[i];
            l = std::min(l, r);
            h = std::max(h, r);
        }
        lo = l;
        hi = h;
        if ((h - l) <= 1e-12 * h) break;
        double mx = 0.0;
        for (double v : y) mx = std::max(mx, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = 0.5 * (y[i] / mx + x[i]);
        double nm = 0.0;
        for (double v : x) nm = std::max(nm, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = std::fabs(x[i]) / nm;
    }
}

// MC of the windowed walk (1D point source at the center).
static void mcWindow(const Model1& m, const std::vector<double>& F, long long H,
                     std::uint64_t seed, bool window, double& mean, double& eW2) {
    const double alpha = 0.1, beta = 4.0;
    const int N = m.gx;
    const int sx = N / 2;
    const double wRef = F[sx];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long double sum = 0.0L, sum2 = 0.0L;
    for (long long h = 0; h < H; ++h) {
        struct P { int x; double w; };
        std::vector<P> st;
        st.push_back({sx, 1.0});
        double score = 0.0;
        while (!st.empty()) {
            P p = st.back();
            st.pop_back();
            while (true) {
                double w = p.w * m.s(p.x + 1);
                double imp[2];
                imp[0] = (p.x == 0) ? 0.0 : F[p.x - 1];
                imp[1] = (p.x == N - 1) ? 1.0 : F[p.x + 1];
                const double sumI = imp[0] + imp[1];
                int dir = 1;
                double q = 0.5;
                if (sumI <= 0.0) {
                    dir = (U(rng) < 0.5) ? 0 : 1;
                    q = 0.5;
                } else {
                    q = imp[0] / sumI;
                    dir = (U(rng) < q) ? 0 : 1;
                    q = imp[dir] / sumI;
                    if (q < 1e-12) q = 1e-12;
                    if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
                }
                w *= 0.5 / q;
                if (dir == 1 && p.x == N - 1) { score += w; break; }
                int nx = (dir == 0) ? p.x - 1 : p.x + 1;
                if (nx < 0) break;  // lost
                if (window) {
                    const double pred = w * F[nx] / wRef;
                    if (pred > beta) {
                        int ns = static_cast<int>(std::ceil(pred / beta));
                        if (ns > 64) ns = 64;
                        for (int k = 1; k < ns; ++k) st.push_back({nx, w / ns});
                        w /= ns;
                    } else if (pred < alpha) {
                        const double ps = pred / alpha;
                        if (U(rng) >= ps) break;
                        w /= ps;
                    }
                }
                p.x = nx;
                p.w = w;
            }
        }
        sum += score;
        sum2 += static_cast<long double>(score) * score;
    }
    mean = static_cast<double>(sum / H);
    eW2 = static_cast<double>(sum2 / H);
}

int main() {
    const int nb = 4;
    std::cout << "Exp086: validation of the windowed second-moment operator (small dense case)\n";
    std::cout << "1D chain 8 nodes, nb=" << nb << " bins -> " << (8 * nb) << " states\n";
    std::cout << "checks: (1) node-marginal with window off == M2, (2) rho with Collatz bounds,\n";
    std::cout << "        (3) dense (I-A)^-1 rhs vs MC of the windowed walk\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model1 m;
    const int N = m.gx;
    // exact adjoint T (dense 8x8)
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int i = 0; i < N; ++i) {
        const double si = m.s(i + 1);
        atT(i, i) = 1.0;
        if (i > 0) atT(i, i - 1) -= si / 2.0;
        if (i == N - 1) bvec[i] += si / 2.0;
        else atT(i, i + 1) -= si / 2.0;
    }
    std::vector<double> T = solveLinear(N, AT, bvec);
    const double tRef = T[N / 2];

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef << std::fixed
              << "\n\n| m | rho analog | marginal check | rho window [lo, hi] | E[W^2]/T^2 dense | E[W^2]/T^2 MC |\n";
    std::cout << "|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    for (int mm : {8, 12, 16, 20, 30}) {
        while (cur < mm) {
            for (int i = 0; i < N; ++i) {
                double sum = 0.0;
                if (i > 0) sum += f[i - 1];
                if (i < N - 1) sum += f[i + 1];
                const double si = m.s(i + 1);
                const double bi = (i == N - 1) ? si / 2.0 : 0.0;
                R[i] = (f[i] - (si / 2.0) * sum) - bi;
            }
            for (int i = 0; i < N; ++i) f[i] -= R[i];
            ++cur;
        }
        // analog rho (window off operator, node marginal)
        std::vector<double> A0, rhs0;
        int Nn = 0;
        buildOperator(m, f, nb, false, A0, rhs0, Nn);
        const int D = Nn * nb;
        // node marginal of A0 vs M2 entry-by-entry via dense sum over columns
        double margErr = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                double sum = 0.0;
                for (int b = 0; b < nb; ++b)
                    for (int b2 = 0; b2 < nb; ++b2)
                        sum += A0[(static_cast<size_t>(i) * nb + b) * D +
                                  (static_cast<size_t>(j) * nb + b2)];
                // M2[i][j]
                double m2 = 0.0;
                const double si = m.s(i + 1);
                const double fac = si / 2.0;
                double imp0 = (i == 0) ? 0.0 : std::max(f[i - 1], 0.0);
                double imp1 = (i == N - 1) ? 1.0 : std::max(f[i + 1], 0.0);
                const double sumI = imp0 + imp1;
                if (j == i - 1 && imp0 > 0.0) m2 += fac * fac / (imp0 / sumI);
                if (j == i + 1 && imp1 > 0.0) m2 += fac * fac / (imp1 / sumI);
                margErr = std::max(margErr, std::fabs(sum - m2 * nb));
            }
        double lo0 = 0.0, hi0 = 0.0;
        denseRho(A0, D, lo0, hi0);

        // window operator
        std::vector<double> A1, rhs1;
        buildOperator(m, f, nb, true, A1, rhs1, Nn);
        double lo1 = 0.0, hi1 = 0.0;
        denseRho(A1, D, lo1, hi1);
        // direct dense solve u = (I-A1)^-1 rhs1 (rhs is per state)
        std::vector<double> Iminus = A1;
        for (int i = 0; i < D; ++i) Iminus[static_cast<size_t>(i) * D + i] = 1.0 - Iminus[static_cast<size_t>(i) * D + i];
        std::vector<double> u = solveLinear(D, Iminus, rhs1);
        const int sb = [&] {
            const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
            int b = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
            return std::min(std::max(b, 0), nb - 1);
        }();
        const double uSrc = u[static_cast<size_t>(N / 2) * nb + sb];
        // cross-checks: residual of the direct solve and an independent
        // Neumann iteration (converges since rho<1)
        double res = 0.0;
        for (int i = 0; i < D; ++i) {
            double sum = 0.0;
            for (int j = 0; j < D; ++j)
                sum += Iminus[static_cast<size_t>(i) * D + j] * u[j];
            res = std::max(res, std::fabs(sum - rhs1[i]));
        }
        std::vector<double> un(D, 0.0), tmp(D, 0.0);
        for (int it = 0; it < 5000; ++it) {
            for (int i = 0; i < D; ++i) {
                double sum = rhs1[i];
                for (int j = 0; j < D; ++j)
                    sum += A1[static_cast<size_t>(i) * D + j] * un[j];
                tmp[i] = sum;
            }
            double diff = 0.0;
            for (int i = 0; i < D; ++i) diff = std::max(diff, std::fabs(tmp[i] - un[i]));
            un.swap(tmp);
            if (diff < 1e-14) break;
        }
        std::cout << "  [check m=" << mm << "] direct-solve residual=" << std::scientific
                  << res << ", Neumann u_src/T^2=" << un[static_cast<size_t>(N / 2) * nb + sb] / (tRef * tRef)
                  << std::fixed << "\n";

        double mean = 0.0, eW2 = 0.0;
        mcWindow(m, f, 1000000, 4242, true, mean, eW2);
        std::cout << "| " << mm << " | " << std::setprecision(4) << hi0 << " | "
                  << std::scientific << std::setprecision(2) << margErr << std::fixed
                  << " | [" << std::setprecision(6) << lo1 << ", " << hi1 << "] | "
                  << std::scientific << std::setprecision(4) << uSrc / (tRef * tRef) << " | "
                  << eW2 / (tRef * tRef) << std::fixed << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the marginal check compares the fiber-summed dense operator (window off)\n";
    std::cout << "  with M2 times nb; 0 means the construction is exact.\n";
    std::cout << "- Collatz bounds certify rho of the explicit matrix (min ratio, max ratio).\n";
    std::cout << "- the dense solve is direct Gaussian elimination (no Neumann iteration), so\n";
    std::cout << "  disagreement with MC would point at the operator, not at convergence.\n";
    return 0;
}
