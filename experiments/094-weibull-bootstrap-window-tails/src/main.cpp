// Exp094: bootstrap CI for the Weibull tail shape beta and the
// window-enabled Hill tail index for all sources (point/plane/volume).
// 3D 16x16x16 xyz periodic stop field (m_cert=24), 200k histories per row.
// beta from log(-log S) vs log W (top 1%), percentile bootstrap B=100.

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

// one history from (sx,sy,sz); window W=I, alpha/beta (0 disables)
static double runHistory(std::mt19937_64& rng, const Model& m,
                         const std::vector<double>& I, double alpha, double beta,
                         int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, sz, 1.0});
    const double wRef = I[nodeIndex(m, sx, sy, sz)];
    double score = 0.0;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            double w = p.w * m.s(p.x, p.y);
            double imp[6];
            int stt[6];
            long long dst[6];
            for (int d = 0; d < m.dirs; ++d) {
                dst[d] = 0;
                stt[d] = stepResolve(m, p.x, p.y, p.z, d, dst[d]);
                if (stt[d] == 1) imp[d] = I[dst[d]];
                else if (stt[d] == 0) imp[d] = 1.0;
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
            if (stt[dir] == 0) { score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * I[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k) st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return score;
}

struct HillOut { double xi = 0.0, se = 0.0, lo = 0.0, hi = 0.0; int k = 0; };

static HillOut hill(std::vector<double> w) {
    HillOut out;
    w.erase(std::remove_if(w.begin(), w.end(), [](double v) { return !(v > 0.0); }), w.end());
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

// Weibull-type tail shape beta: regression of log(-log S) on log W over the top 1%.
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

struct BootBeta { double lo = 0.0, hi = 0.0, mean = 0.0; };

static BootBeta bootstrapBeta(const std::vector<double>& ws, int B, std::uint64_t seed) {
    BootBeta out;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<size_t> pick(0, ws.size() - 1);
    std::vector<double> xs(ws.size());
    std::vector<double> betas;
    betas.reserve(B);
    for (int b = 0; b < B; ++b) {
        for (size_t i = 0; i < ws.size(); ++i) xs[i] = ws[pick(rng)];
        betas.push_back(weibullBeta(xs));
    }
    std::sort(betas.begin(), betas.end());
    out.lo = betas[static_cast<size_t>(0.025 * (B - 1))];
    out.hi = betas[static_cast<size_t>(0.975 * (B - 1))];
    double s = 0.0;
    for (double v : betas) s += v;
    out.mean = s / B;
    return out;
}

int main() {    const int g = 16;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp094: Weibull beta bootstrap CI + window-enabled tails for all sources\n";
    std::cout << "3D 16x16x16 xyz periodic, m_cert=24 field, 200k histories per row\n";
    std::cout << "Hill xi (95% CI), Weibull shape beta (top 1%) with B=100 bootstrap CI\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    std::vector<double> F(static_cast<size_t>(m.size()), 0.0), R(static_cast<size_t>(m.size()), 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);
    const int N = static_cast<int>(m.size());

    struct Src { std::string name; int kind; };
    const std::vector<Src> srcs = {
        {"point (8,8,8)", 0}, {"plane x=1", 1}, {"volume uniform", 2}};

    std::cout << "\n| source | window | maxW/T | Hill xi | Hill CI | Weibull beta | beta boot CI |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 0) srcNodes.push_back(nodeIndex(m, 8, 8, 8));
        else if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z)); }
        else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        std::uniform_int_distribution<int> pick(0, static_cast<int>(srcNodes.size()) - 1);
        for (int wi = 0; wi < 2; ++wi) {
            const bool win = (wi == 1);
            std::vector<double> ws;
            ws.reserve(static_cast<size_t>(S * H));
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                for (long long h = 0; h < H; ++h) {
                    const int start = srcNodes[pick(rng)];
                    ws.push_back(runHistory(rng, m, F, win ? alpha : 0.0, win ? beta : 0.0,
                                            start % g + 1, (start / g) % g + 1,
                                            start / (g * g) + 1));
                }
            }
            HillOut ho = hill(ws);
            std::vector<double> sorted = ws;
            std::sort(sorted.begin(), sorted.end(), std::greater<double>());
            double mean = 0.0;
            for (double v : ws) mean += v;
            mean /= ws.size();
            const double betaHat = weibullBeta(ws);
            BootBeta bb = bootstrapBeta(ws, 100, 9001ULL + static_cast<std::uint64_t>(s.kind) * 17ULL + (win ? 1ULL : 0ULL));
            std::cout << "| " << s.name << " | " << (win ? "on" : "off") << " | "
                      << std::scientific << std::setprecision(3) << sorted.front() / mean
                      << std::fixed << " | " << std::setprecision(3) << ho.xi << " | ["
                      << ho.lo << ", " << ho.hi << "] | " << betaHat << " | ["
                      << bb.lo << ", " << bb.hi << "] |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- window W=f [0.1,4] for every source (inert when maxW/T < beta).\n";
    std::cout << "- Weibull beta > 1 suggests a light/bounded tail; a power-law tail has beta -> 0.\n";
    std::cout << "- beta CI: percentile bootstrap over histories, B=100.\n";
    return 0;
}
