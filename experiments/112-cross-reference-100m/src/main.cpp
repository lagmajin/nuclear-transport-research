// Exp112: cross-term reference at H=100M.
// 1D L=8, m=8 field, windowed walk (W=f [0.1,4]), S=5 seeds x 20M.
// Accumulates E[sum W_i^2] and E[(sum W_i)^2] at the 10M/40M/100M cutoffs
// (no weight storage), to decide between the operator candidates:
// no-cross 1.09, (1-1/n) cross 2.16, (n-1) cross 3.12.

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

static void residual(const Model1& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    const int N = m.gx;
    for (int i = 0; i < N; ++i) {
        double sum = 0.0;
        if (i > 0) sum += f[i - 1];
        if (i < N - 1) sum += f[i + 1];
        const double si = m.s(i + 1);
        const double bi = (i == N - 1) ? si / 2.0 : 0.0;
        R[i] = (f[i] - (si / 2.0) * sum) - bi;
    }
}
static void jacobiStep(const Model1& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

int main() {
    const int S = 5;
    const long long Hper = 20000000;  // 5 x 20M = 100M
    const std::uint64_t baseSeed = 20261223ULL;
    const double alpha = 0.1, beta = 4.0;
    const int mSteps = 8;

    std::cout << "Exp112: cross-term reference at H=100M (1D L=8, m=8, window [0.1,4])\n";
    std::cout << "S=" << S << " x 20M = 100M histories; cutoffs after complete seeds\n";
    std::cout << "operator candidates: no-cross 1.09, (1-1/n) cross 2.16, (n-1) cross 3.12\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model1 m;
    const int N = m.gx;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    for (int k = 0; k < mSteps; ++k) jacobiStep(m, f, R);
    const int sx = N / 2;
    const double wRef = f[sx];

    std::cout << "\n| H | E[sum W^2]/T^2 | E[(sum W)^2]/T^2 |\n";
    std::cout << "|---|---|---|\n";

    long double sumSq = 0.0L, sum2 = 0.0L, sumScore = 0.0L;
    long long n = 0;
    long long nextCut = 20000000LL;
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
        for (long long h = 0; h < Hper; ++h) {
            std::uniform_real_distribution<double> U(0.0, 1.0);
            struct P { int x; double w; };
            std::vector<P> st;
            st.push_back({sx, 1.0});
            double s2 = 0.0, ss = 0.0;
            while (!st.empty()) {
                P p = st.back();
                st.pop_back();
                while (true) {
                    double w = p.w * m.s(p.x + 1);
                    double imp[2];
                    imp[0] = (p.x == 0) ? 0.0 : f[p.x - 1];
                    imp[1] = (p.x == N - 1) ? 1.0 : f[p.x + 1];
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
                    if (dir == 1 && p.x == N - 1) {
                        s2 += w * w;
                        ss += w;
                        break;
                    }
                    int nx = (dir == 0) ? p.x - 1 : p.x + 1;
                    if (nx < 0) break;
                    const double pred = w * f[nx] / wRef;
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
            sumScore += ss;
            sum2 += static_cast<long double>(ss) * ss;
            ++n;
            if (n == nextCut) {
                const double mean = static_cast<double>(sumScore / n);
                std::cout << "| " << n << " | " << std::scientific << std::setprecision(4)
                          << static_cast<double>(sumSq / n) / (mean * mean) << " | "
                          << static_cast<double>(sum2 / n) / (mean * mean) << std::fixed
                          << " |\n";
                nextCut += 20000000LL;
            }
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- E[sum W^2] should match the no-cross operator (~1.09).\n";
    std::cout << "- E[(sum W)^2] decides between the cross candidates (2.16 vs 3.12).\n";
    std::cout << "- both are normalized by the squared sample mean of the history score at that cutoff.\n";
    return 0;
}
