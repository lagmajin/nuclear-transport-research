// Exp092: GPD-MLE confirmation of the source-dependent tail indices.
// Same 3D periodic stop field and sources as Exp091; GPD shape by profile
// likelihood at k=500/2000/10000 with asymptotic CI xi +/- 1.96(1+xi)/sqrt(k).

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

// one analog history from a start node; returns the score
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

struct HillOut {
    double xi = 0.0, se = 0.0, lo = 0.0, hi = 0.0;
    int k = 0;
    long long n = 0;
};

static HillOut hill(std::vector<double> w) {
    HillOut out;
    w.erase(std::remove_if(w.begin(), w.end(), [](double v) { return !(v > 0.0); }), w.end());
    out.n = static_cast<long long>(w.size());
    if (w.size() < 100) return out;
    std::sort(w.begin(), w.end(), std::greater<double>());
    const int n = static_cast<int>(w.size());
    std::vector<double> cum(n + 1, 0.0);
    for (int i = 0; i < n; ++i) cum[i + 1] = cum[i] + std::log(w[i]);
    int kBest = -1;
    double best = 1e300;
    for (int k = 50; k <= n / 10; k = std::max(k + 1, static_cast<int>(k * 1.2))) {
        const double x1 = (cum[k] - k * std::log(w[k])) / k;
        const int k2 = std::max(10, k / 2);
        const double x2 = (cum[k2] - k2 * std::log(w[k2])) / k2;
        const double mse = (x1 - x2) * (x1 - x2) + x1 * x1 / k;
        if (mse < best) { best = mse; kBest = k; }
    }
    out.k = kBest;
    out.xi = (cum[kBest] - kBest * std::log(w[kBest])) / kBest;
    out.se = out.xi / std::sqrt(static_cast<double>(kBest));
    out.lo = out.xi - 1.96 * out.se;
    out.hi = out.xi + 1.96 * out.se;
    return out;
}

struct GpdFit {
    double xi = 0.0, sigma = 0.0, se = 0.0, lo = 0.0, hi = 0.0;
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
    profileLogLik(y, out.xi, out.sigma);
    out.se = (1.0 + out.xi) / std::sqrt(static_cast<double>(k));
    out.lo = out.xi - 1.96 * out.se;
    out.hi = out.xi + 1.96 * out.se;
    return out;
}

int main()
{
    const int g = 16;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp092: GPD-MLE confirmation of the source-dependent tail indices\n";
    std::cout << "3D 16x16x16 xyz periodic, field at m_cert=24, S=5 x H=40k per source\n";
    std::cout << "Hill xi (Exp091) plus GPD-MLE xi at k=500/2000/10000 with CI; E[W^2] finite iff xi<0.5\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    const int N = static_cast<int>(m.size());
    std::vector<double> F(N, 0.0), R(N, 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);

    struct Src { std::string name; int kind; };  // 0 point, 1 plane, 2 volume
    const std::vector<Src> srcs = {
        {"point (8,8,8)", 0}, {"plane x=1", 1}, {"volume uniform", 2}};

    std::cout << "\n| source | nodes | Hill xi | Hill CI | GPD 500 | GPD 2000 | GPD 10000 | GPD CI (2000) |\n";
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
        HillOut ho = hill(ws);
        std::vector<double> sorted = ws;
        sorted.erase(std::remove_if(sorted.begin(), sorted.end(),
                                    [](double v) { return !(v > 0.0); }),
                     sorted.end());
        std::sort(sorted.begin(), sorted.end(), std::greater<double>());
        auto gpdAt = [&](int k) {
            const int kk = std::min(k, static_cast<int>(sorted.size()) / 10);
            const double u = sorted[kk];
            std::vector<double> y;
            y.reserve(kk);
            for (int i = 0; i < kk; ++i) y.push_back(sorted[i] / u - 1.0);
            return gpdMle(y);
        };
        GpdFit g500 = gpdAt(500), g2k = gpdAt(2000), g10k = gpdAt(10000);
        std::cout << "| " << s.name << " | " << srcNodes.size() << " | "
                  << std::setprecision(3) << ho.xi << " | [" << ho.lo << ", " << ho.hi
                  << "] | " << g500.xi << " | " << g2k.xi << " | " << g10k.xi << " | ["
                  << g2k.lo << ", " << g2k.hi << "] |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- Hill xi from the pooled weights of each source distribution.\n";
    std::cout << "- xi >= 0.5 means E[W^2] is infinite (tail index <= 2); xi < 0.5 is\n";
    std::cout << "  consistent with finite variance.\n";
    std::cout << "- the source changes the weight distribution even though the M2 kernel\n";
    std::cout << "  (and hence m_cert) does not.\n";
    return 0;
}
