// Exp087: minimal debug of the windowed second-moment operator.
// 1D chain of 8 nodes. With nb=1 (window off) the operator is exactly M2 and
// u_src must equal the analog E[W^2]. Two rhs variants are compared at nb=4:
//   rhs_node : the exit term m2_exit (bin-independent; correct for
//              phi = V/w^2 as derived)
//   rhs_wabs : w_abs^2 * m2_exit (the variant of Exp086)
// For each: rho (Collatz), dense solve, Neumann iteration and MC E[W^2].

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
static void buildOp(const Model1& m, const std::vector<double>& F, int nb, int rhsMode,
                    std::vector<double>& A, std::vector<double>& rhs, int& D) {
    const int N = m.gx;
    D = N * nb;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), span = std::log(beta) - logAlpha;
    auto binOf = [&](double lw) {
        int b = static_cast<int>(std::llround((lw - logAlpha) / span * (nb - 1)));
        return std::min(std::max(b, 0), nb - 1);
    };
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
                if (wp > beta) {
                    int ns = static_cast<int>(std::ceil(wp / beta));
                    if (ns > 64) ns = 64;
                    g = 1.0 / ns;
                    wpp = wp / ns;
                } else if (wp < alpha) {
                    const double ps = wp / alpha;
                    g = 1.0 / ps;
                    wpp = alpha;
                }
                const int tb = binOf(std::log(wpp));
                A[r * D + static_cast<size_t>(j) * nb + tb] += m2 * g;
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

int main() {
    std::cout << "Exp087: minimal debug of the second-moment operator\n";
    std::cout << "1D chain 8 nodes; nb=1 (pure M2) and nb=4 with two rhs variants\n";
    std::cout << "u_src is compared with the MC E[W^2] and with T_ref^2\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model1 m;
    const int N = m.gx;
    // exact adjoint T (dense)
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
    // solver unit test: (I-M2) x = (I-M2) 1 must return x = 1
    {
        std::vector<double> M2(static_cast<size_t>(N) * N, 0.0);
        for (int i = 0; i < N; ++i) {
            const double si = m.s(i + 1) / 2.0;
            if (i > 0) M2[static_cast<size_t>(i) * N + (i - 1)] = si;
            if (i < N - 1) M2[static_cast<size_t>(i) * N + (i + 1)] = si;
        }
        std::vector<double> Im = M2;
        for (int i = 0; i < N; ++i) Im[static_cast<size_t>(i) * N + i] = 1.0 - Im[static_cast<size_t>(i) * N + i];
        std::vector<double> b(N, 0.0), ones(N, 1.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) b[i] += Im[static_cast<size_t>(i) * N + j] * ones[j];
        std::vector<double> xs = solveLinear(N, Im, b);
        double err = 0.0;
        for (int i = 0; i < N; ++i) err = std::max(err, std::fabs(xs[i] - 1.0));
        std::cout << "\nsolver unit test (I-M2)x=(I-M2)1: max|x-1| = " << std::scientific
                  << err << std::fixed << "\n";
    }

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef
              << ", T_ref^2=" << tRef * tRef << std::fixed << "\n\n";

    std::cout << "| m | nb | rhs | rho [lo, hi] | u_src dense | u_src Neumann | u_src MC | dense/T^2 |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";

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
        const int src = N / 2;
        for (int nb : {4, 8, 16}) {
            for (int rmode : std::vector<int>{0}) {
                std::vector<double> A, rhs;
                int D = 0;
                buildOp(m, f, nb, rmode, A, rhs, D);
                double lo = 0.0, hi = 0.0;
                denseBounds(A, D, lo, hi);
                std::vector<double> Im = A;
                for (int i = 0; i < D; ++i)
                    for (int j = 0; j < D; ++j)
                        Im[static_cast<size_t>(i) * D + j] = ((i == j) ? 1.0 : 0.0) - A[static_cast<size_t>(i) * D + j];
                std::vector<double> u = solveLinear(D, Im, rhs);
                // Neumann
                std::vector<double> un(D, 0.0), tmp(D, 0.0);
                int nIt = 0;
                for (; nIt < 100000; ++nIt) {
                    for (int i = 0; i < D; ++i) {
                        double sum = rhs[i];
                        for (int j = 0; j < D; ++j)
                            sum += A[static_cast<size_t>(i) * D + j] * un[j];
                        tmp[i] = sum;
                    }
                    double diff = 0.0;
                    for (int i = 0; i < D; ++i) diff = std::max(diff, std::fabs(tmp[i] - un[i]));
                    un.swap(tmp);
                    if (diff < 1e-15) break;
                }
                const int sb = (nb == 1) ? 0 : [&] {
                    const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
                    int b = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
                    return std::min(std::max(b, 0), nb - 1);
                }();
                const double eW2 = mcEW2(m, f, 1000000, 4242, true);
                {
                    double rD = 0.0, rN = 0.0;
                    for (int i = 0; i < D; ++i) {
                        double sd = -rhs[i], sn = -rhs[i];
                        for (int j = 0; j < D; ++j) {
                            sd += Im[static_cast<size_t>(i) * D + j] * u[j];
                            sn += Im[static_cast<size_t>(i) * D + j] * un[j];
                        }
                        rD = std::max(rD, std::fabs(sd));
                        rN = std::max(rN, std::fabs(sn));
                    }
                    std::cout << "  [true-res m=" << mm << " nb=" << nb << " rhs=" << rmode
                              << "] dense=" << std::scientific << rD << " neumann=" << rN
                              << std::fixed << "\n";
                }
                if (mm == 30 && nb == 1) {
                    std::cout << "  [dump] rhs:";
                    for (int i = 0; i < D; ++i) std::cout << " " << std::scientific << std::setprecision(3) << rhs[i];
                    std::cout << "\n  [dump] u  :";
                    for (int i = 0; i < D; ++i) std::cout << " " << u[i];
                    std::cout << "\n  [dump] un :";
                    for (int i = 0; i < D; ++i) std::cout << " " << un[i];
                    std::cout << std::fixed << "\n";
                }
                double resD = 0.0, resN = 0.0;
                for (int i = 0; i < D; ++i) {
                    double sd = rhs[i], sn = rhs[i];
                    for (int j = 0; j < D; ++j) {
                        sd += Im[static_cast<size_t>(i) * D + j] * u[j];
                        sn += Im[static_cast<size_t>(i) * D + j] * un[j];
                    }
                    // Im is I-A, so the residual is Im*u - rhs evaluated below
                    sd -= rhs[i];
                    sn -= rhs[i];
                    resD = std::max(resD, std::fabs(sd));
                    resN = std::max(resN, std::fabs(sn));
                }
                std::cout << "  [res m=" << mm << " nb=" << nb << " rhs=" << rmode
                          << "] dense=" << std::scientific << resD << " neumann=" << resN
                          << std::fixed << "\n";
                std::cout << "| " << mm << " | " << nb << " | "
                          << (rmode == 0 ? "node" : "wabs") << " | ["
                          << std::setprecision(6) << lo << ", " << hi << "] | "
                          << std::scientific << std::setprecision(4)
                          << u[static_cast<size_t>(src) * nb + sb] << " | "
                          << un[static_cast<size_t>(src) * nb + sb] << " | " << eW2 << " | "
                          << std::fixed << u[static_cast<size_t>(src) * nb + sb] / (tRef * tRef)
                          << " |\n";
                if (mm == 30 && nb == 1) std::cout << "  [neumann] iters=" << nIt << "\n";
            }
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- with nb=1 the operator is M2 itself and rhs is the exit term, so u_src must\n";
    std::cout << "  equal the MC E[W^2].\n";
    std::cout << "- rhs 'node' is the bin-independent exit term; 'wabs' is w_abs^2 times it\n";
    std::cout << "  (the Exp086 variant).\n";
    return 0;
}
