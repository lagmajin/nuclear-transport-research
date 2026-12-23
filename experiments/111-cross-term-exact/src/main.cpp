// Exp108: windowed second-moment operator on a tiny exactly solvable state
// space. 1D chain of 4 nodes, nb=2/4/8 log bins over [0.1,4] (8/16/32 states).
// Certification of rho by Collatz-Wielandt bounds on the explicit matrix,
// plus a direct dense solve u=(I-A)^-1 rhs and an MC E[W^2] cross-check.
// Settles the blocked question "is rho_window < 1?".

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

struct Built {
    std::vector<double> A;  // D x D
    std::vector<double> rhs;
    int D = 0;
};

// Builds the windowed second-moment operator on (node, log bin) states.
static Built build(const Model1& m, const std::vector<double>& F, int nb, bool window = true,
                    const std::vector<double>& T = {}, bool cross = false) {
    Built out;
    const int N = m.gx;
    out.D = N * nb;
    const int D = out.D;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), span = std::log(beta) - logAlpha;
    std::vector<double> logW(nb);
    for (int b = 0; b < nb; ++b) logW[b] = logAlpha + span * b / (nb - 1);
    auto binOf = [&](double lw) {
        int b = static_cast<int>(std::llround((lw - logAlpha) / span * (nb - 1)));
        return std::min(std::max(b, 0), nb - 1);
    };
    out.A.assign(static_cast<size_t>(D) * D, 0.0);
    out.rhs.assign(D, 0.0);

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
                    out.rhs[r] += m2;
                    continue;
                }
                const int j = (d == 0) ? i - 1 : i + 1;
                if (j < 0) continue;
                const double logRatio = std::log(fac / q) +
                                        std::log(std::max(F[j], 1e-300)) -
                                        std::log(std::max(F[i], 1e-300));
                const double wp = std::exp(logW[b] + logRatio);
                double g = 1.0, wpp = wp;
                int ns = 1;
                if (window && wp > beta) {
                    ns = static_cast<int>(std::ceil(wp / beta));
                    if (ns > 64) ns = 64;
                    g = 1.0 / ns;
                    wpp = wp / ns;
                } else if (window && wp < alpha) {
                    const double ps = wp / alpha;
                    g = 1.0 / ps;
                    wpp = alpha;
                }
                const int tb = binOf(std::log(wpp));
                if (cross && ns > 1) {
                    // pair terms between the n split branches: n(n-1) E[W_1]^2
                    const double ct = (1.0 - 1.0 / ns) * T[j] * T[j];
                    out.rhs[static_cast<size_t>(j) * nb + tb] += ct;
                }
                out.A[r * D + static_cast<size_t>(j) * nb + tb] += m2 * g;
            }
        }
    }
    return out;
}

// Collatz-Wielandt bounds via a damped power iteration on A.
static void collatz(const std::vector<double>& A, int D, double& lo, double& hi) {
    std::vector<long double> x(D, 1.0L), y(D, 0.0L);
    lo = 0.0;
    hi = 0.0;
    for (int it = 0; it < 40000; ++it) {
        for (int i = 0; i < D; ++i) {
            long double s = 0.0L;
            for (int j = 0; j < D; ++j) s += A[static_cast<size_t>(i) * D + j] * x[j];
            y[i] = s;
        }
        long double l = std::numeric_limits<long double>::infinity(), h = 0.0L;
        for (int i = 0; i < D; ++i) {
            if (!(x[i] > 0.0L)) continue;
            const long double r = y[i] / x[i];
            l = std::min(l, r);
            h = std::max(h, r);
        }
        lo = static_cast<double>(l);
        hi = static_cast<double>(h);
        if ((h - l) <= 1e-12L * h) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = std::fabs(x[i]) / nm;
    }
}

// MC E[W^2] of the windowed walk.
static void mcBoth(const Model1& m, const std::vector<double>& F, long long H,
                    std::uint64_t seed, double& eSum2, double& eSumSq) {
    const double alpha = 0.1, beta = 4.0;
    const int N = m.gx;
    const int sx = N / 2;
    const double wRef = F[sx];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long double sum2 = 0.0L, sumSq = 0.0L;
    for (long long h = 0; h < H; ++h) {
        struct P { int x; double w; };
        std::vector<P> st;
        st.push_back({sx, 1.0});
        double score = 0.0, scoreSq = 0.0;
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
                if (dir == 1 && p.x == N - 1) { score += w; scoreSq += w * w; break; }
                int nx = (dir == 0) ? p.x - 1 : p.x + 1;
                if (nx < 0) break;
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
                p.x = nx;
                p.w = w;
            }
        }
        sum2 += static_cast<long double>(score) * score;
        sumSq += scoreSq;
    }
    eSum2 = static_cast<double>(sum2 / H);
    eSumSq = static_cast<double>(sumSq / H);
}

int main() {
    std::cout << "Exp110: tiny operator at nb up to 64 (L=8, m=8)\n";
    std::cout << "1D chain 8 nodes, nb=4..64 bins, Collatz-certified rho + dense solve + MC\n";
    std::cout << "E[W^2] finite iff rho_window < 1; the certificate is exact for the explicit matrix\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model1 m;
    const int N = m.gx;
    // exact adjoint T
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
              << "\n\n| m | nb | D | rho analog | rho window [lo, hi] | <1? | u_src/T^2 dense | MC 1M (sumW)^2 | MC 1M sumW^2 | MC 10M (sumW)^2 |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0);
    int cur = 0;
    for (int mm : {8}) {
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
        double rhoAnalog = 0.0;
        {
            Built a0 = build(m, f, 1, false);
            double l = 0.0, h = 0.0;
            collatz(a0.A, a0.D, l, h);
            rhoAnalog = h;
        }
        double mc1 = 0.0, mcSq1 = 0.0, mc10 = 0.0, mcSq10 = 0.0;
        mcBoth(m, f, 1000000, 777, mc1, mcSq1);
        mcBoth(m, f, 10000000, 777, mc10, mcSq10);
        for (int nb : {4, 8, 16, 32, 64}) {
            Built bb = build(m, f, nb, true, T, false);
            Built bc = build(m, f, nb, true, T, true);
            // analog rho: nb=something with window off is not separately built;
            // report the windowed operator only and the analog separately below
            double lo = 0.0, hi = 0.0;
            collatz(bb.A, bb.D, lo, hi);
            std::vector<double> u = solveLinear(bb.D,
                [&] {
                    std::vector<double> Im = bb.A;
                    for (int i = 0; i < bb.D; ++i)
                        for (int j = 0; j < bb.D; ++j)
                            Im[static_cast<size_t>(i) * bb.D + j] =
                                ((i == j) ? 1.0 : 0.0) - bb.A[static_cast<size_t>(i) * bb.D + j];
                    return Im;
                }(), bb.rhs);
            const int sb = [&] {
                const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
                int b = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
                return std::min(std::max(b, 0), nb - 1);
            }();
            const double uSrc = u[static_cast<size_t>(N / 2) * nb + sb];
            std::vector<double> Im2 = bb.A;
            for (int i = 0; i < bb.D; ++i)
                for (int j = 0; j < bb.D; ++j)
                    Im2[static_cast<size_t>(i) * bb.D + j] =
                        ((i == j) ? 1.0 : 0.0) - bb.A[static_cast<size_t>(i) * bb.D + j];
            std::vector<double> uc = solveLinear(bb.D, Im2, bc.rhs);
            const double uSrcCross = uc[static_cast<size_t>(N / 2) * nb + sb];
            std::cout << "| " << mm << " | " << nb << " | " << bb.D << " | " << std::setprecision(4) << rhoAnalog << " | ["
                      << std::scientific << std::setprecision(6) << lo << ", " << hi << "]"
                      << std::fixed << " | " << ((hi < 1.0) ? "yes" : (lo > 1.0 ? "no" : "undecided"))
                      << " | " << std::scientific << std::setprecision(4) << uSrc / (tRef * tRef) << " | " << uSrcCross / (tRef * tRef)
                      << " | " << mc1 / (tRef * tRef) << " | " << mcSq1 / (tRef * tRef) << " | " << mc10 / (tRef * tRef)
                      << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the Collatz bounds certify rho of the explicit matrix; [lo,hi] with hi<1 proves\n";
    std::cout << "  the windowed second moment is finite in this discretization.\n";
    std::cout << "- a negative dense u with rho<1 would indicate a construction bug (the inverse\n";
    std::cout << "  of an M-matrix is nonnegative).\n";
    std::cout << "- MC E[W^2] is the continuous-weight reference; the binned operator converges to\n";
    std::cout << "  it only as nb grows.\n";
    return 0;
}
