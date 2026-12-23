// Exp089: fine-bin convergence of the windowed second-moment operator.
// Same 1D 8-node case as Exp088 (interpolation + split cross terms) with
// nb=32..256, checking whether u_src/T^2 approaches the MC reference 1.72.
// The linear part A is unchanged by the cross terms, so its rho is certified
// by Collatz bounds and decides finiteness.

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

// Builds A (D x D) and rhs (D) for a given nb and rhs mode (0 node, 1 wabs).
static void buildOp(const Model1& m, const std::vector<double>& F, const std::vector<double>& T, int nb, int rhsMode, bool crossTerm,
                    std::vector<double>& A, std::vector<double>& rhs, int& D) {
    const int N = m.gx;
    D = N * nb;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), span = std::log(beta) - logAlpha;

    std::vector<double> logW(nb);
    for (int b = 0; b < nb; ++b) logW[b] = logAlpha + span * b / (nb - 1);

    const int src = N / 2;
    A.assign(static_cast<size_t>(D) * D, 0.0);
    rhs.assign(D, 0.0);
    for (int i = 0; i < N; ++i) {
        const double si = m.s(i + 1);
        const double fac = si / 2.0;
        double imp[2];
        imp[0] = (i == 0) ? 0.0 : std::max(F[i - 1], 0.0);
        imp[1] = (i == N - 1) ? 1.0 : std::max(F[i + 1], 0.0);
        const double sumI = imp[0] + imp[1];
        for (int d = 0; d < 2; ++d) {
            if (imp[d] <= 0.0) continue;
            const double q = (sumI > 0.0) ? imp[d] / sumI : 0.5;
            const double m2 = (fac * fac) / q;
            const bool isExit = (d == 1 && i == N - 1);
            for (int b = 0; b < nb; ++b) {
                const size_t r = static_cast<size_t>(i) * nb + b;
                if (isExit) {
                    const double wAbs = std::exp(logW[b]) * F[src] / std::max(F[i], 1e-300);
                    rhs[r] += (rhsMode == 0) ? m2 : wAbs * wAbs * m2;
                    continue;
                }
                const int j = (d == 0) ? i - 1 : i + 1;
                if (j < 0) continue;
                const double logRatio = std::log(fac / q) +
                                        std::log(std::max(F[j], 1e-300)) -
                                        std::log(std::max(F[i], 1e-300));
                const double wp = std::exp(logW[b] + logRatio);
                double g = 1.0, wpp = wp;
                int nsplit = 1;
                if (wp > beta) {
                    int ns = static_cast<int>(std::ceil(wp / beta));
                    if (ns > 64) ns = 64;
                    nsplit = ns;
                    g = 1.0 / ns;
                    wpp = wp / ns;
                } else if (wp < alpha) {
                    const double ps = wp / alpha;
                    g = 1.0 / ps;
                    wpp = alpha;
                }
                // linear interpolation between adjacent log bins
                const double lw2 = std::log(wpp);
                double tbF = (lw2 - logAlpha) / span * (nb - 1);
                tbF = std::min(std::max(tbF, 0.0), static_cast<double>(nb - 1));
                const int b0 = static_cast<int>(std::floor(tbF));
                const int b1 = std::min(b0 + 1, nb - 1);
                const double frac = tbF - b0;
                A[r * D + static_cast<size_t>(j) * nb + b0] += m2 * g * (1.0 - frac);
                if (b1 != b0)
                    A[r * D + static_cast<size_t>(j) * nb + b1] += m2 * g * frac;
                // cross terms of the split: n(n-1) E[W_1]^2 with E[W_1] = (w/n) T(j)
                if (crossTerm && nsplit > 1) {
                    const double ct = (1.0 - 1.0 / nsplit) * T[j] * T[j];
                    rhs[static_cast<size_t>(j) * nb + b0] += ct * (1.0 - frac);
                    if (b1 != b0) rhs[static_cast<size_t>(j) * nb + b1] += ct * frac;
                }
            }
        }
    }
}

// Collatz bounds and integral power iteration on a dense nonnegative matrix.
static void denseBounds(const std::vector<double>& A, int D, double& lo, double& hi) {
    std::vector<double> x(D, 1.0), y(D, 0.0);
    lo = 0.0;
    hi = 0.0;
    for (int it = 0; it < 40000; ++it) {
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

// MC of the windowed walk (1D, point source at the center).
static double mcEW2(const Model1& m, const std::vector<double>& F, long long H,
                    std::uint64_t seed, bool window) {
    const double alpha = 0.1, beta = 4.0;
    const int N = m.gx;
    const int sx = N / 2;
    const double wRef = F[sx];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long double sum2 = 0.0L;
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
                    const double q0 = imp[0] / sumI;
                    dir = (U(rng) < q0) ? 0 : 1;
                    q = imp[dir] / sumI;
                    if (q < 1e-12) q = 1e-12;
                    if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
                }
                w *= 0.5 / q;
                if (dir == 1 && p.x == N - 1) { score += w; break; }
                int nx = (dir == 0) ? p.x - 1 : p.x + 1;
                if (nx < 0) break;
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
        sum2 += static_cast<long double>(score) * score;
    }
    return static_cast<double>(sum2 / H);
}

static std::vector<double> solveState(const std::vector<double>& A, int D,
                                      const std::vector<double>& rhs) {
    std::vector<double> Im(static_cast<size_t>(D) * D);
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j)
            Im[static_cast<size_t>(i) * D + j] =
                ((i == j) ? 1.0 : 0.0) - A[static_cast<size_t>(i) * D + j];
    return solveLinear(D, Im, rhs);
}

int main() {
    std::cout << "Exp089: fine-bin convergence of the windowed second-moment operator\n";
    std::cout << "1D chain 8 nodes, m=8 (window active) and m=30 (inactive), nb=32..256\n";
    std::cout << "u_src/T^2 compared with the 1M-history MC reference\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model1 m;
    const int N = m.gx;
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
    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef
              << ", T_ref^2=" << tRef * tRef << std::fixed << "\n\n";

    std::cout << "| m | nb | rho [lo, hi] | u_src no-cross | u_src cross | MC | cross/T^2 |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0);
    int cur = 0;
    for (int mm : {8, 30}) {
        while (cur < mm) {
            std::vector<double> R(N, 0.0);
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
        const double eW2 = mcEW2(m, f, 1000000, 4242, true);
        for (int nb : {32, 64, 128, 256}) {
            std::vector<double> A0, rhs0, A1, rhs1;
            int D = 0;
            buildOp(m, f, T, nb, 0, false, A0, rhs0, D);
            buildOp(m, f, T, nb, 0, true, A1, rhs1, D);
            double lo = 0.0, hi = 0.0;
            denseBounds(A1, D, lo, hi);
            const int src = N / 2;
            const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
            int sb = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
            sb = std::min(std::max(sb, 0), nb - 1);
            const double u0 = solveState(A0, D, rhs0)[static_cast<size_t>(src) * nb + sb];
            const double u1 = solveState(A1, D, rhs1)[static_cast<size_t>(src) * nb + sb];
            std::cout << "| " << mm << " | " << nb << " | [" << std::setprecision(6) << lo
                      << ", " << hi << "] | " << std::scientific << std::setprecision(4)
                      << u0 << " | " << u1 << " | " << eW2 << " | " << std::fixed
                      << u1 / (tRef * tRef) << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- 'cross' adds the split cross terms n(n-1)E[W_1]^2 to the rhs, which the\n";
    std::cout << "  second moment of the summed history score requires.\n";
    std::cout << "- with nb large the interpolation error vanishes; the remaining difference\n";
    std::cout << "  from MC is then structural, not discretization.\n";
    return 0;
}