// Exp083: m=49 boundary field tail at H up to 100,000,000.
// Streaming top-K heap (K = n/100 for the Hill estimator, capped at 1M) plus
// running count/sum, so memory stays O(K). Snapshots at H=1M/10M/100M:
// Hill (k=1%), GPD MLE at k=2000 with CI, maxW/mean, q99.9/mean.
// 2D 32x32, S=5 seeds, rho(m=49)=1.205 (divergent, Exp041/046).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct ModelG {
    int gx = 32, gy = 32;
    int bx = 20;
    double b = 0.15;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

static void residualBuf(const ModelG& m, const std::vector<double>& f,
                        std::vector<double>& R) {
    int gx = m.gx, gy = m.gy;
    for (int y0 = 0; y0 < gy; ++y0)
        for (int x0 = 0; x0 < gx; ++x0) {
            int i = y0 * gx + x0;
            double sum = 0.0;
            if (x0 > 0) sum += f[y0 * gx + (x0 - 1)];
            if (x0 < gx - 1) sum += f[y0 * gx + (x0 + 1)];
            if (y0 > 0) sum += f[(y0 - 1) * gx + x0];
            if (y0 < gy - 1) sum += f[(y0 + 1) * gx + x0];
            double si = m.s(x0 + 1, y0 + 1);
            double Lf = f[i] - (si / 4.0) * sum;
            double bi = (x0 == gx - 1) ? (si / 4.0) : 0.0;
            R[i] = Lf - bi;
        }
}
static void jacobiStep(const ModelG& m, std::vector<double>& f, std::vector<double>& R) {
    residualBuf(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

static double runHistory(std::mt19937_64& rng, const ModelG& m,
                         const std::vector<double>& I, int sx, int sy) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy;
    double w = 1.0;
    while (true) {
        w *= m.s(x, y);
        double imp[4];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDXg(x - 1, y, m.gx)];
        if (x == m.gx) imp[1] = 1.0; else imp[1] = I[IDXg(x + 1, y, m.gx)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDXg(x, y - 1, m.gx)];
        if (y == m.gy) imp[3] = 0.0; else imp[3] = I[IDXg(x, y + 1, m.gx)];
        double sumI = 0.0;
        for (int d = 0; d < 4; ++d) {
            if (imp[d] < 0.0) imp[d] = 0.0;
            sumI += imp[d];
        }
        int dir = 3;
        double q = 0.25;
        if (sumI <= 0.0) {
            dir = static_cast<int>(U(rng) * 4.0);
            if (dir > 3) dir = 3;
            q = 0.25;
        } else {
            double r = U(rng) * sumI;
            double cum = 0.0;
            for (int d = 0; d < 4; ++d) {
                cum += imp[d];
                if (r < cum) { dir = d; break; }
            }
            q = imp[dir] / sumI;
            if (q < 1e-12) q = 1e-12;
            if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
        }
        w *= 0.25 / q;
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0 || ny == 0 || ny == m.gy + 1) return 0.0;
        if (nx == m.gx + 1) return w;
        x = nx; y = ny;
    }
}

struct GpdFit {
    double xi = 0.0, sigma = 0.0, se = 0.0, lo = 0.0, hi = 0.0, logLik = 0.0;
};

static double profileLogLik(const std::vector<double>& y, double xi, double& sigmaOut) {
    const int k = static_cast<int>(y.size());
    const double ymax = *std::max_element(y.begin(), y.end());
    if (std::fabs(xi) < 1e-8) {
        double s = 0.0;
        for (double v : y) s += v;
        s /= k;
        sigmaOut = s;
        return -k * std::log(s) - k;
    }
    auto F = [&](double sig) {
        double sum = 0.0;
        for (double v : y) sum += v / (sig + xi * v);
        return (xi + 1.0) * sum - k;
    };
    double lo = 1e-300, hi = std::max(1.0, ymax) * 1e3;
    if (xi < 0.0) lo = -xi * ymax * (1.0 + 1e-12);
    lo = std::max(lo, 1e-300);
    while (F(hi) > 0.0 && hi < 1e300) hi *= 10.0;
    for (int it = 0; it < 80; ++it) {
        double mid = std::sqrt(lo * hi);
        if (F(mid) > 0.0) lo = mid;
        else hi = mid;
    }
    const double sig = std::sqrt(lo * hi);
    sigmaOut = sig;
    double ll = -k * std::log(sig);
    for (double v : y) ll -= (1.0 + 1.0 / xi) * std::log1p(xi * v / sig);
    return ll;
}

static GpdFit gpdMle(const std::vector<double>& y) {
    GpdFit out;
    const int k = static_cast<int>(y.size());
    if (k < 50) return out;
    double a = -0.45, b = 2.0;
    const double gr = 0.6180339887498949;
    double c = b - gr * (b - a), d = a + gr * (b - a);
    double sigTmp = 0.0;
    double fc = profileLogLik(y, c, sigTmp), fd = profileLogLik(y, d, sigTmp);
    for (int it = 0; it < 60; ++it) {
        if (fc > fd) {
            b = d; d = c; fd = fc;
            c = b - gr * (b - a);
            fc = profileLogLik(y, c, sigTmp);
        } else {
            a = c; c = d; fc = fd;
            d = a + gr * (b - a);
            fd = profileLogLik(y, d, sigTmp);
        }
    }
    out.xi = 0.5 * (a + b);
    out.logLik = profileLogLik(y, out.xi, out.sigma);
    out.se = (1.0 + out.xi) / std::sqrt(static_cast<double>(k));
    out.lo = out.xi - 1.96 * out.se;
    out.hi = out.xi + 1.96 * out.se;
    return out;
}

int main() {
    const int g = 32;
    const int S = 5;
    const long long Hper = 20000000;  // 5 x 20M = 100M total
    const long long K = 1000001;      // top-K kept (> n/100 at n=100M)
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;

    std::cout << "Exp083: m=49 boundary field tail at H up to 100,000,000\n";
    std::cout << "2D 32x32, S=" << S << ", streaming top-K heap (K=" << K
              << "); snapshots after complete seeds (20M..100M)\n";
    std::cout << "E[W^2] finite iff xi<0.5; rho(m=49)=1.205 (divergent)\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    m.bx = 20;
    const int N = g * g;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    for (int k = 0; k < 49; ++k) jacobiStep(m, f, R);

    std::vector<double> heap;  // min-heap of the largest K weights
    heap.reserve(K);
    std::greater<double> cmp;
    long long n = 0;
    long double sum = 0.0L;
    const std::vector<long long> cutoffs = {20000000LL, 40000000LL, 60000000LL, 80000000LL, 100000000LL};

    std::cout << "\n| H | Hill (1%) | GPD xi (k=2000) | 95% CI | maxW/mean | q99.9/mean | GPD verdict |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    auto snapshot = [&]() {
        std::vector<double> w(heap);
        std::sort(w.begin(), w.end(), std::greater<double>());
        const double mean = static_cast<double>(sum / n);
        const int k1 = std::min(static_cast<int>(n / 100), static_cast<int>(w.size()) - 2);
        double hill = 0.0;
        {
            double s = 0.0;
            for (int i = 0; i < k1; ++i) s += std::log(w[i]);
            hill = (s - k1 * std::log(w[k1])) / k1;
        }
        const int k = 2000;
        const double u = w[k];
        std::vector<double> y;
        y.reserve(k);
        for (int i = 0; i < k; ++i) y.push_back(w[i] / u - 1.0);
        GpdFit fit = gpdMle(y);
        const double q999 = w[static_cast<size_t>(0.001 * (w.size() - 1))];
        std::cout << "| " << n << " | " << std::setprecision(3) << hill << " | " << fit.xi
                  << " | [" << fit.lo << ", " << fit.hi << "] | " << std::scientific
                  << std::setprecision(3) << w.front() / mean << std::fixed << " | "
                  << q999 / mean << " | "
                  << ((fit.lo > 0.5) ? "infinite" : (fit.hi < 0.5 ? "finite" : "undecided"))
                  << " |\n";
    };

    size_t nextCut = 0;
    for (int si = 0; si < S && nextCut < cutoffs.size(); ++si) {
        std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
        for (long long h = 0; h < Hper && nextCut < cutoffs.size(); ++h) {
            const double sc = runHistory(rng, m, f, sx, sy);
            ++n;
            sum += sc;
            if (heap.size() < static_cast<size_t>(K)) {
                heap.push_back(sc);
                std::push_heap(heap.begin(), heap.end(), cmp);
            } else if (sc > heap.front()) {
                std::pop_heap(heap.begin(), heap.end(), cmp);
                heap.back() = sc;
                std::push_heap(heap.begin(), heap.end(), cmp);
            }
            if (n == cutoffs[nextCut]) {
                snapshot();
                ++nextCut;
            }
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the top-K heap keeps the largest weights only; the mean uses all histories.\n";
    std::cout << "- Hill uses k=n/100 of the kept top-K (K=n/100 at the 100M snapshot).\n";
    std::cout << "- maxW/mean and q99.9/mean use the sample mean as the T_ref estimate.\n";
    return 0;
}
