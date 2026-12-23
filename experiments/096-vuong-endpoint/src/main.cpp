// Exp096: Weibull-type vs Pareto tail families by a Vuong test (instead of R^2)
// on the plane/volume source weights, plus an endpoint statement from the
// GPD shape CI (a finite upper endpoint requires xi < 0).
// 3D 16x16x16 xyz periodic stop field (m_cert=24), 200k histories per source.
// Threshold u = the k-th weight, k = n/100 for both models.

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

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) nx = m.gx; else if (nx > m.gx) nx = 1;
    if (ny < 1) ny = m.gy; else if (ny > m.gy) ny = 1;
    if (nz < 1) nz = m.gz; else if (nz > m.gz) nz = 1;
    outIdx = nodeIndex(m, nx, ny, nz);
    return 1;
}

static void residual(const Model& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    const int dirs = m.dirs;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double sum = 0.0;
                for (int d = 0; d < dirs; ++d) {
                    long long o = 0;
                    if (stepResolve(m, x, y, z, d, o) == 1) sum += f[o];
                }
                const double si = m.s(x, y);
                const double bi = (x == m.gx) ? si / dirs : 0.0;
                R[i] = (f[i] - (si / dirs) * sum) - bi;
            }
}
static void jacobiStep(const Model& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

static double runHistory(std::mt19937_64& rng, const Model& m,
                         const std::vector<double>& F, int x, int y, int z) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double w = 1.0;
    while (true) {
        w *= m.s(x, y);
        double imp[6];
        int st[6];
        long long dst[6];
        for (int d = 0; d < m.dirs; ++d) {
            dst[d] = 0;
            st[d] = stepResolve(m, x, y, z, d, dst[d]);
            if (st[d] == 1) imp[d] = F[dst[d]];
            else if (st[d] == 0) imp[d] = 1.0;
            else imp[d] = 0.0;
        }
        double sumI = 0.0;
        for (int d = 0; d < m.dirs; ++d) {
            if (imp[d] < 0.0) imp[d] = 0.0;
            sumI += imp[d];
        }
        int dir = m.dirs - 1;
        double q = 1.0 / m.dirs;
        if (sumI <= 0.0) {
            dir = static_cast<int>(U(rng) * m.dirs);
            if (dir > m.dirs - 1) dir = m.dirs - 1;
            q = 1.0 / m.dirs;
        } else {
            double r = U(rng) * sumI;
            double cum = 0.0;
            for (int d = 0; d < m.dirs; ++d) {
                cum += imp[d];
                if (r < cum) { dir = d; break; }
            }
            q = imp[dir] / sumI;
            if (q < 1e-12) q = 1e-12;
            if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
        }
        w *= (1.0 / m.dirs) / q;
        if (st[dir] == 0) return w;
        if (st[dir] == -1) return 0.0;
        x = static_cast<int>(dst[dir] % m.gx) + 1;
        y = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
        z = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
    }
}

struct GpdFit { double xi = 0.0, sigma = 0.0; };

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
    auto G = [&](double sig) {
        double sum = 0.0;
        for (double v : y) sum += v / (sig + xi * v);
        return (xi + 1.0) * sum - k;
    };
    double lo = 1e-300, hi = std::max(1.0, ymax) * 1e3;
    if (xi < 0.0) lo = -xi * ymax * (1.0 + 1e-12);
    lo = std::max(lo, 1e-300);
    while (G(hi) > 0.0 && hi < 1e300) hi *= 10.0;
    for (int it = 0; it < 80; ++it) {
        double mid = std::sqrt(lo * hi);
        if (G(mid) > 0.0) lo = mid;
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
    if (y.size() < 50) return out;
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
    profileLogLik(y, out.xi, out.sigma);
    return out;
}

// Weibull-type tail shape from the top 1% (as in Exp093/094).
static double weibullBeta(const std::vector<double>& wIn) {
    std::vector<double> w = wIn;
    w.erase(std::remove_if(w.begin(), w.end(), [](double v) { return !(v > 0.0); }), w.end());
    std::sort(w.begin(), w.end(), std::greater<double>());
    const int n = static_cast<int>(w.size());
    const int kMax = std::max(20, n / 100);
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int cnt = 0;
    for (int i = 1; i <= kMax; ++i) {
        const double x = std::log(w[i]);
        const double y = std::log(-std::log(static_cast<double>(i) / n));
        sx += x; sy += y; sxx += x * x; sxy += x * y;
        ++cnt;
    }
    const double den = cnt * sxx - sx * sx;
    return (cnt * sxy - sx * sy) / den;
}

int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp096: Weibull vs Pareto tail families by a Vuong test + endpoint CI\n";
    std::cout << "3D 16x16x16 xyz periodic, m_cert=24 field, 200k histories per source, k=n/100\n";
    std::cout << "Vuong z>0 favors Pareto (GPD), z<0 favors Weibull; |z|>1.96 is significant\n";
    std::cout << "a finite upper endpoint requires GPD xi<0 (CI reported)\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    std::vector<double> F(static_cast<size_t>(m.size()), 0.0), R(static_cast<size_t>(m.size()), 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);
    const int N = static_cast<int>(m.size());

    struct Src { std::string name; int kind; };
    const std::vector<Src> srcs = {
        {"point (8,8,8)", 0}, {"plane x=1", 1}, {"volume uniform", 2}};

    std::cout << "\n| source | k | GPD xi | xi 95% CI | endpoint? | Weibull beta | Vuong z | favored |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 0) srcNodes.push_back(nodeIndex(m, 8, 8, 8));
        else if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z)); }
        else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        std::uniform_int_distribution<int> pick(0, static_cast<int>(srcNodes.size()) - 1);
        std::vector<double> ws;
        ws.reserve(static_cast<size_t>(S * H));
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                const int start = srcNodes[pick(rng)];
                ws.push_back(runHistory(rng, m, F, start % g + 1, (start / g) % g + 1,
                                        start / (g * g) + 1));
            }
        }
        ws.erase(std::remove_if(ws.begin(), ws.end(), [](double v) { return !(v > 0.0); }),
                 ws.end());
        std::sort(ws.begin(), ws.end(), std::greater<double>());
        const int n = static_cast<int>(ws.size());
        const int k = n / 100;
        const double u = ws[k];
        std::vector<double> y;
        y.reserve(k);
        for (int i = 0; i < k; ++i) y.push_back(ws[i] - u);  // exceedances
        GpdFit fit = gpdMle(y);
        const double seXi = (1.0 + fit.xi) / std::sqrt(static_cast<double>(k));
        const double loXi = fit.xi - 1.96 * seXi, hiXi = fit.xi + 1.96 * seXi;
        const double beta = weibullBeta(ws);
        const double c = -std::log(static_cast<double>(k) / n) / std::pow(u, beta);
        // Vuong: per-observation log-likelihood difference (GPD - Weibull)
        double sumD = 0.0, sumD2 = 0.0;
        for (double yi : y) {
            const double t = u + yi;
            const double lgpd = -std::log(fit.sigma) - (1.0 + 1.0 / fit.xi) *
                                std::log1p(fit.xi * yi / fit.sigma);
            const double lwei = std::log(c * beta) + (beta - 1.0) * std::log(t) -
                                c * (std::pow(t, beta) - std::pow(u, beta));
            const double d = lgpd - lwei;
            sumD += d;
            sumD2 += d * d;
        }
        const double meanD = sumD / k;
        const double varD = std::max(1e-300, sumD2 / k - meanD * meanD);
        const double z = std::sqrt(static_cast<double>(k)) * meanD / std::sqrt(varD);
        std::cout << "| " << s.name << " | " << k << " | " << std::setprecision(3) << fit.xi
                  << " | [" << loXi << ", " << hiXi << "] | "
                  << ((hiXi < 0.0) ? "bounded" : "unbounded (xi>0)")
                  << " | " << beta << " | " << z << " | "
                  << ((z > 1.96) ? "Pareto" : (z < -1.96 ? "Weibull" : "tie")) << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- GPD exceedances over u (k-th weight), MLE by profile likelihood; CI\n";
    std::cout << "  xi +/- 1.96 (1+xi)/sqrt(k).\n";
    std::cout << "- Weibull-type tail S(t)=exp(-c t^beta) with beta from the log-log slope and\n";
    std::cout << "  c calibrated by S(u)=k/n.\n";
    std::cout << "- Vuong z = sqrt(k) mean(d) / sd(d), d = log f_GPD - log f_Weibull.\n";
    return 0;
}
