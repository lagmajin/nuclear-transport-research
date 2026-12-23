// Exp081: GPD maximum-likelihood estimation with a threshold-stability plot
// and an asymptotic xi confidence interval.
// 2D 32x32 fields m=32/49/56/66, 200k positive weights each.
// Profile likelihood over xi (bisection for sigma), golden-section over xi;
// Var(xi) ~ (1+xi)^2/k. E[W^2] finite iff xi < 0.5.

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

// profile log-likelihood over xi with sigma solved by bisection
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
    // ensure a bracket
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
    // golden-section over xi in [-0.45, 2.0]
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
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;

    std::cout << "Exp081: GPD MLE with threshold stability and xi CI\n";
    std::cout << "2D 32x32, 200k histories per field; exceedances over the k-th weight\n";
    std::cout << "CI: xi +/- 1.96 (1+xi)/sqrt(k); E[W^2] finite iff xi < 0.5\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    m.bx = 20;
    const int N = g * g;
    const std::vector<int> ks = {200, 500, 1000, 2000, 5000, 10000, 20000};

    std::cout << "\n| m | rho (Exp) | k | xi MLE | 95% CI | verdict |\n";
    std::cout << "|---|---|---|---|---|---|\n";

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
        const int n = static_cast<int>(ws.size());
        for (int k : ks) {
            if (k > n / 10) continue;
            const double u = ws[k];
            std::vector<double> y;
            y.reserve(k);
            for (int i = 0; i < k; ++i) y.push_back(ws[i] / u - 1.0);
            GpdFit fit = gpdMle(y);
            std::cout << "| " << mm << " | " << std::setprecision(4) << rhoRef << " | " << k
                      << " | " << std::setprecision(3) << fit.xi << " | [" << fit.lo << ", "
                      << fit.hi << "] | ";
            if (fit.lo > 0.5) std::cout << "infinite";
            else if (fit.hi < 0.5) std::cout << "finite";
            else std::cout << "undecided";
            std::cout << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- xi MLE by profile likelihood (bisection for sigma, golden section for xi).\n";
    std::cout << "- the threshold-stability plot is the table itself: a plateau in xi over k\n";
    std::cout << "  indicates a reliable tail fit; drifting values indicate poor convergence.\n";
    std::cout << "- the CI is asymptotic and ignores the threshold choice.\n";
    return 0;
}
