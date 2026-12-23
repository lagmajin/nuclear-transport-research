// Exp079: bootstrap (bias-aware) confidence intervals for the Hill tail index,
// replacing the asymptotic xi +/- 1.96 xi/sqrt(k) of Exp078.
// 2D 32x32 fields m=32/49/56/66 (rho 11.47 / 1.205 / 1.071 / 0.978), 200k
// histories each. B bootstrap replicates: (a) k fixed at the point k*,
// (b) k re-selected per replicate. Verdict vs 0.5 compared with Exp078.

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

// one analog history (point source)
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

struct HillOut {
    double xi = 0.0, se = 0.0, lo = 0.0, hi = 0.0;
    int k = 0;
};

// Hill on a descending-sorted sample with the Exp078 k-selection.
static HillOut hillSorted(const std::vector<double>& w) {
    HillOut out;
    const int n = static_cast<int>(w.size());
    if (n < 100) return out;
    std::vector<double> cum(n + 1, 0.0);
    for (int i = 0; i < n; ++i) cum[i + 1] = cum[i] + std::log(w[i]);
    auto xiAt = [&](int k) { return (cum[k] - k * std::log(w[k])) / k; };
    int kBest = -1;
    double best = 1e300;
    for (int k = 50; k <= n / 10; k = std::max(k + 1, static_cast<int>(k * 1.2))) {
        const double x1 = xiAt(k);
        const double x2 = xiAt(std::max(10, k / 2));
        const double mse = (x1 - x2) * (x1 - x2) + x1 * x1 / k;
        if (mse < best) { best = mse; kBest = k; }
    }
    if (kBest < 0) return out;
    out.k = kBest;
    out.xi = xiAt(kBest);
    out.se = out.xi / std::sqrt(static_cast<double>(kBest));
    out.lo = out.xi - 1.96 * out.se;
    out.hi = out.xi + 1.96 * out.se;
    return out;
}

static double xiFixedK(const std::vector<double>& w, int k) {
    double sum = 0.0;
    for (int i = 0; i < k; ++i) sum += std::log(w[i]);
    return (sum - k * std::log(w[k])) / k;
}

struct BootOut {
    double loCond = 0.0, hiCond = 0.0, loK = 0.0, hiK = 0.0;
    double meanK = 0.0, bias = 0.0;
};

static BootOut bootstrapHill(std::vector<double> w, int kPoint, int B,
                             std::uint64_t seed) {
    BootOut out;
    std::mt19937_64 rng(seed);
    const int n = static_cast<int>(w.size());
    std::uniform_int_distribution<int> pick(0, n - 1);
    std::vector<double> xs(n), xiCond(B, 0.0), xiK(B, 0.0);
    double sumK = 0.0;
    for (int b = 0; b < B; ++b) {
        for (int i = 0; i < n; ++i) xs[i] = w[pick(rng)];
        std::sort(xs.begin(), xs.end(), std::greater<double>());
        // drop non-positive entries at the end
        int np = n;
        while (np > 0 && !(xs[np - 1] > 0.0)) --np;
        std::vector<double> v(xs.begin(), xs.begin() + np);
        HillOut h = hillSorted(v);
        xiK[b] = h.xi;
        sumK += h.xi;
        xiCond[b] = (kPoint < np) ? xiFixedK(v, kPoint) : h.xi;
    }
    auto quantile = [](std::vector<double>& a, double q) {
        std::sort(a.begin(), a.end());
        const double idx = q * (a.size() - 1);
        const size_t i = static_cast<size_t>(std::floor(idx));
        const size_t j = std::min(i + 1, a.size() - 1);
        const double t = idx - static_cast<double>(i);
        return a[i] * (1.0 - t) + a[j] * t;
    };
    out.loCond = quantile(xiCond, 0.025);
    out.hiCond = quantile(xiCond, 0.975);
    out.loK = quantile(xiK, 0.025);
    out.hiK = quantile(xiK, 0.975);
    out.meanK = sumK / B;
    return out;
}

int main() {
    const int g = 32;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;
    const int B = 200;

    std::cout << "Exp079: bootstrap (bias-aware) Hill CI on the 2D boundary fields\n";
    std::cout << "2D 32x32, 200k histories per field, B=" << B
              << " bootstrap replicates\n";
    std::cout << "verdict: infinite iff CI low > 0.5; finite iff CI high < 0.5; else undecided\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    m.bx = 20;
    const int N = g * g;

    std::cout << "\n| m | rho (Exp) | xi | k* | asym CI (Exp078) | boot CI (k fixed) | boot CI (k re-sel) | boot bias | verdict asym / boot |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    const std::vector<std::pair<int, double>> ladder = {
        {32, 11.47}, {49, 1.205}, {56, 1.071}, {66, 0.978}};
    for (const auto& [mm, rhoRef] : ladder) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        std::vector<double> ws;
        ws.reserve(static_cast<size_t>(S * H));
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                double sc = runHistory(rng, m, f, sx, sy);
                if (sc > 0.0) ws.push_back(sc);
            }
        }
        std::sort(ws.begin(), ws.end(), std::greater<double>());
        HillOut ho = hillSorted(ws);
        BootOut bo = bootstrapHill(ws, ho.k, B, 424242ULL + static_cast<std::uint64_t>(mm));
        bo.bias = bo.meanK - ho.xi;
        auto verdict = [](double lo, double hi) {
            if (lo > 0.5) return "infinite";
            if (hi < 0.5) return "finite";
            return "undecided";
        };
        std::cout << "| " << mm << " | " << std::setprecision(4) << rhoRef << " | "
                  << std::setprecision(3) << ho.xi << " | " << ho.k << " | ["
                  << ho.lo << ", " << ho.hi << "] | [" << bo.loCond << ", " << bo.hiCond
                  << "] | [" << bo.loK << ", " << bo.hiK << "] | " << bo.bias << " | "
                  << verdict(ho.lo, ho.hi) << " / " << verdict(bo.loK, bo.hiK) << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the bootstrap resamples the 200k observed weights with replacement; it can\n";
    std::cout << "  capture sampling variability and Hill bias at the observed tail, but not the\n";
    std::cout << "  mass of the true tail beyond the largest observed weight.\n";
    std::cout << "- 'boot bias' = mean of the k-reselected bootstrap xi minus the point xi.\n";
    std::cout << "- rho (Exp) is the certified spectral radius from Exp042/044/046.\n";
    return 0;
}
