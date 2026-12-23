// Exp095: shape-free bounded-tail check + point-source window tail at H x4.
// 3D 16x16x16 xyz periodic stop field (m_cert=24).
// For each source (plane/volume analog, point analog/window):
//   - maxW/T at H=40k and 160k (endpoint stability: bounded -> stable),
//   - R^2 of the Weibull fit (log(-log S) vs log W) and the Pareto fit
//     (log S vs log W) on the top 1% - a shape-free comparison of the two
//     tail families,
//   - Hill xi (MSE k) at both H.
// The point-source window row is the "larger H" re-check of Exp094.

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

// window W=I with alpha/beta (alpha=0 disables)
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

struct Row {
    double maxW = 0.0, hill = 0.0, r2Weib = 0.0, r2Pareto = 0.0;
    int k = 0;
};

static Row analyze(std::vector<double>& ws) {
    Row out;
    ws.erase(std::remove_if(ws.begin(), ws.end(), [](double v) { return !(v > 0.0); }), ws.end());
    std::sort(ws.begin(), ws.end(), std::greater<double>());
    const int n = static_cast<int>(ws.size());
    out.maxW = ws.front();
    std::vector<double> cum(n + 1, 0.0);
    for (int i = 0; i < n; ++i) cum[i + 1] = cum[i] + std::log(ws[i]);
    int kBest = -1;
    double best = 1e300;
    for (int k = 50; k <= n / 10; k = std::max(k + 1, static_cast<int>(k * 1.2))) {
        const double x1 = (cum[k] - k * std::log(ws[k])) / k;
        const int k2 = std::max(10, k / 2);
        const double x2 = (cum[k2] - k2 * std::log(ws[k2])) / k2;
        const double mse = (x1 - x2) * (x1 - x2) + x1 * x1 / k;
        if (mse < best) { best = mse; kBest = k; }
    }
    out.k = kBest;
    out.hill = (cum[kBest] - kBest * std::log(ws[kBest])) / kBest;
    // R^2 of the Weibull and Pareto fits on the top 1%
    const int kTop = std::max(50, n / 100);
    auto r2 = [&](bool weibull) {
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (int i = 1; i <= kTop; ++i) {
            const double x = std::log(ws[i]);
            const double y = weibull
                ? std::log(-std::log(static_cast<double>(i) / n))
                : std::log(static_cast<double>(i) / n);
            sx += x; sy += y; sxx += x * x; sxy += x * y;
        }
        const double den = kTop * sxx - sx * sx;
        const double slope = (kTop * sxy - sx * sy) / den;
        const double inter = (sy - slope * sx) / kTop;
        double ssRes = 0, ssTot = 0;
        const double my = sy / kTop;
        for (int i = 1; i <= kTop; ++i) {
            const double x = std::log(ws[i]);
            const double y = weibull
                ? std::log(-std::log(static_cast<double>(i) / n))
                : std::log(static_cast<double>(i) / n);
            const double fit = inter + slope * x;
            ssRes += (y - fit) * (y - fit);
            ssTot += (y - my) * (y - my);
        }
        return 1.0 - ssRes / ssTot;
    };
    out.r2Weib = r2(true);
    out.r2Pareto = r2(false);
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const long long H1 = 40000, H4 = 160000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp095: shape-free bounded-tail check + point-source window tail at H x4\n";
    std::cout << "3D 16x16x16 xyz periodic, m_cert=24 field, S=" << S << "\n";
    std::cout << "endpoint stability: maxW/T at H=40k vs 160k; R^2 of Weibull vs Pareto fits (top 1%)\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    std::vector<double> F(static_cast<size_t>(m.size()), 0.0), R(static_cast<size_t>(m.size()), 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);
    const int N = static_cast<int>(m.size());

    struct Src { std::string name; int kind; int window; };
    const std::vector<Src> srcs = {
        {"point", 0, 0}, {"point", 0, 1}, {"plane x=1", 1, 0}, {"volume", 2, 0}};

    std::cout << "\n| source | window | H | maxW/T | Hill xi | Weibull R^2 | Pareto R^2 |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 0) srcNodes.push_back(nodeIndex(m, 8, 8, 8));
        else if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z)); }
        else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        std::uniform_int_distribution<int> pick(0, static_cast<int>(srcNodes.size()) - 1);
        for (long long H : {H1, H4}) {
            std::vector<double> ws;
            ws.reserve(static_cast<size_t>(S * H));
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                for (long long h = 0; h < H; ++h) {
                    const int start = srcNodes[pick(rng)];
                    ws.push_back(runHistory(rng, m, F, s.window ? alpha : 0.0,
                                            s.window ? beta : 0.0, start % g + 1,
                                            (start / g) % g + 1, start / (g * g) + 1));
                }
            }
            Row row = analyze(ws);
            std::cout << "| " << s.name << " | " << (s.window ? "on" : "off") << " | "
                      << (H / 1000) << "k | " << std::scientific << std::setprecision(3)
                      << row.maxW << std::fixed << " | " << std::setprecision(3) << row.hill
                      << " | " << row.r2Weib << " | " << row.r2Pareto << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- maxW is divided by nothing here; compare the same row across H (40k vs 160k):\n";
    std::cout << "  a bounded tail stabilizes, a heavy tail keeps growing.\n";
    std::cout << "- Weibull fit: log(-log S) vs log W; Pareto fit: log S vs log W (top 1%).\n";
    std::cout << "- the higher R^2 selects the better tail family (shape-free comparison).\n";
    std::cout << "- the window is mean-preserving; it changes the weight distribution only.\n";
    return 0;
}
