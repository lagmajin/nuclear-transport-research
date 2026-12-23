// Exp090: is the 19% gap real? The operator's no-cross value should equal
// E[sum W_i^2], the cross-term value E[(sum W_i)^2]. Both are measured by MC,
// together with the MC's own uncertainty (top-0.1% share of the squared
// contributions). 1D 8-node chain, m=8, nb=64/256.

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

// Builds A and both rhs variants (0 = node exit term for phi=E[sum W_i^2]/w^2,
// 1 = with split cross terms for phi=E[(sum W_i)^2]/w^2).
static void buildOp(const Model1& m, const std::vector<double>& F,
                    const std::vector<double>& T, int nb, bool crossTerm,
                    std::vector<double>& A, std::vector<double>& rhs, int& D) {
    const int N = m.gx;
    D = N * nb;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), span = std::log(beta) - logAlpha;
    std::vector<double> logW(nb);
    for (int b = 0; b < nb; ++b) logW[b] = logAlpha + span * b / (nb - 1);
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
            if (d == 1 && i == N - 1) {
                for (int b = 0; b < nb; ++b) rhs[static_cast<size_t>(i) * nb + b] += m2;
                continue;
            }
            const int j = (d == 0) ? i - 1 : i + 1;
            if (j < 0) continue;
            const double logRatio = std::log(fac / q) +
                                    std::log(std::max(F[j], 1e-300)) -
                                    std::log(std::max(F[i], 1e-300));
            for (int b = 0; b < nb; ++b) {
                const size_t r = static_cast<size_t>(i) * nb + b;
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
                const double lw2 = std::log(wpp);
                double tbF = (lw2 - logAlpha) / span * (nb - 1);
                tbF = std::min(std::max(tbF, 0.0), static_cast<double>(nb - 1));
                const int b0 = static_cast<int>(std::floor(tbF));
                const int b1 = std::min(b0 + 1, nb - 1);
                const double frac = tbF - b0;
                A[r * D + static_cast<size_t>(j) * nb + b0] += m2 * g * (1.0 - frac);
                if (b1 != b0)
                    A[r * D + static_cast<size_t>(j) * nb + b1] += m2 * g * frac;
                if (crossTerm && nsplit > 1) {
                    const double ct = (1.0 - 1.0 / nsplit) * T[j] * T[j];
                    rhs[static_cast<size_t>(j) * nb + b0] += ct * (1.0 - frac);
                    if (b1 != b0) rhs[static_cast<size_t>(j) * nb + b1] += ct * frac;
                }
            }
        }
    }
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

// MC returning E[sum W_i^2], E[(sum W_i)^2] and the top-0.1% share of the
// squared history scores.
static void mcBoth(const Model1& m, const std::vector<double>& F, long long H,
                   std::uint64_t seed, double& eSumSq, double& eSum2, double& topShare) {
    const double alpha = 0.1, beta = 4.0;
    const int N = m.gx;
    const int sx = N / 2;
    const double wRef = F[sx];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long double sumSq = 0.0L, sum2 = 0.0L;
    std::vector<double> h2;
    h2.reserve(static_cast<size_t>(H));
    for (long long h = 0; h < H; ++h) {
        struct P { int x; double w; };
        std::vector<P> st;
        st.push_back({sx, 1.0});
        long double s2 = 0.0L, ss = 0.0L;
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
                if (dir == 1 && p.x == N - 1) { s2 += (long double)w * w; ss += w; break; }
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
        sumSq += s2;
        sum2 += ss * ss;
        h2.push_back(static_cast<double>(ss * ss));
    }
    std::sort(h2.begin(), h2.end(), std::greater<double>());
    const size_t nTop = std::max<size_t>(1, h2.size() / 1000);
    long double tot = 0.0L, top = 0.0L;
    for (double v : h2) tot += v;
    for (size_t i = 0; i < nTop; ++i) top += h2[i];
    eSumSq = static_cast<double>(sumSq / H);
    eSum2 = static_cast<double>(sum2 / H);
    topShare = static_cast<double>(top / tot);
}

int main() {
    std::cout << "Exp090: is the 19% operator-vs-MC gap real?\n";
    std::cout << "no-cross operator vs E[sum W_i^2]; cross operator vs E[(sum W_i)^2]\n";
    std::cout << "1D chain 8 nodes, m=8, MC 10M histories, nb=64/256\n";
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
    const double t2 = tRef * tRef;

    std::vector<double> f(N, 0.0);
    for (int k = 0; k < 8; ++k) {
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
    }

    double eSumSq = 0.0, eSum2 = 0.0, topShare = 0.0;
    mcBoth(m, f, 10000000, 4242, eSumSq, eSum2, topShare);

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef
              << ", T_ref^2=" << t2 << std::fixed << "\n";
    std::cout << "MC: E[sum W_i^2]/T^2=" << std::setprecision(4) << eSumSq / t2
              << ", E[(sum W_i)^2]/T^2=" << eSum2 / t2
              << ", top-0.1% share of (sum W)^2 = " << topShare << "\n\n";

    std::cout << "| nb | operator no-cross /T^2 | MC sum W^2 /T^2 | operator cross /T^2 | MC (sum W)^2 /T^2 |\n";
    std::cout << "|---|---|---|---|---|\n";
    for (int nb : {64, 256}) {
        std::vector<double> A0, rhs0, A1, rhs1;
        int D = 0;
        buildOp(m, f, T, nb, false, A0, rhs0, D);
        buildOp(m, f, T, nb, true, A1, rhs1, D);
        const int src = N / 2;
        const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
        int sb = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
        sb = std::min(std::max(sb, 0), nb - 1);
        const double u0 = solveState(A0, D, rhs0)[static_cast<size_t>(src) * nb + sb];
        const double u1 = solveState(A1, D, rhs1)[static_cast<size_t>(src) * nb + sb];
        std::cout << "| " << nb << " | " << std::scientific << std::setprecision(4)
                  << u0 / t2 << " | " << eSumSq / t2 << " | " << u1 / t2 << " | "
                  << eSum2 / t2 << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- if the no-cross operator matches E[sum W_i^2], the linear part is exact and\n";
    std::cout << "  the remaining difference is in the cross-term handling or the MC noise.\n";
    std::cout << "- the top-0.1% share measures how much of the MC second moment comes from a\n";
    std::cout << "  handful of histories, i.e. how uncertain the MC reference is.\n";
    return 0;
}
