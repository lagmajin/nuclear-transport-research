// Exp080: generalised Pareto (GPD) tail fit on the top weights, as an
// extrapolating alternative to the Hill estimator.
// 2D 32x32 fields m=32/49/56/66 (rho 11.47/1.205/1.071/0.978), 200k histories.
// GPD shape xi by probability-weighted moments for exceedances over the k-th
// largest weight, k = 500/2000/10000. E[W^2] finite iff xi < 0.5.
// Compared with the Hill xi at k = 1% (Exp078/079).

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

// GPD shape by probability-weighted moments (Hosking-Wallis).
// Exceedances y_i = W_i/u - 1 (ascending), plotting position p_i=(i-0.35)/k.
static double gpdPwmXi(const std::vector<double>& yAsc) {
    const int k = static_cast<int>(yAsc.size());
    if (k < 20) return std::numeric_limits<double>::quiet_NaN();
    long double a0 = 0.0L, a1 = 0.0L;
    for (int i = 0; i < k; ++i) {
        const long double yi = yAsc[i];
        const long double pi = (static_cast<long double>(i + 1) - 0.35L) / k;
        a0 += yi;
        a1 += (1.0L - pi) * yi;
    }
    a0 /= k;
    a1 /= k;
    const long double den = a0 - 2.0L * a1;
    if (!(den > 0.0L)) return std::numeric_limits<double>::quiet_NaN();
    return static_cast<double>(2.0L - a0 / den);
}

int main() {
    const int g = 32;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;

    std::cout << "Exp080: GPD tail fit on the top weights vs the Hill verdict\n";
    std::cout << "2D 32x32, 200k histories per field; GPD shape xi (PWM) at k=500/2000/10000\n";
    std::cout << "E[W^2] finite iff xi < 0.5; Hill xi at k=1% for comparison\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    m.bx = 20;
    const int N = g * g;

    std::cout << "\n| m | rho (Exp) | Hill (1%) | GPD xi k=500 | k=2000 | k=10000 | GPD verdict (k=2000) |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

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
        // Hill at k = 1%
        int k1 = std::max(50, n / 100);
        double hill = 0.0;
        {
            double sum = 0.0;
            for (int i = 0; i < k1; ++i) sum += std::log(ws[i]);
            hill = (sum - k1 * std::log(ws[k1])) / k1;
        }
        double gxi[3];
        const int ks[3] = {500, 2000, 10000};
        for (int ki = 0; ki < 3; ++ki) {
            const int k = std::min(ks[ki], n / 10);
            const double u = ws[k];
            std::vector<double> y;
            y.reserve(k);
            for (int i = 0; i < k; ++i) y.push_back(ws[i] / u - 1.0);
            std::sort(y.begin(), y.end());
            gxi[ki] = gpdPwmXi(y);
        }
        std::cout << "| " << mm << " | " << std::setprecision(4) << rhoRef << " | "
                  << std::setprecision(3) << hill << " | " << gxi[0] << " | " << gxi[1]
                  << " | " << gxi[2] << " | "
                  << ((gxi[1] < 0.5) ? "finite" : "infinite") << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- GPD xi from probability-weighted moments of exceedances over the k-th weight;\n";
    std::cout << "  a positive xi with xi<0.5 implies a finite second moment at the fitted tail.\n";
    std::cout << "- the GPD fit extrapolates the shape, but the fitted tail still comes from the\n";
    std::cout << "  observed sample; it cannot invent mass beyond the largest weight.\n";
    std::cout << "- Hill (1%) reproduces Exp078/079.\n";
    return 0;
}
