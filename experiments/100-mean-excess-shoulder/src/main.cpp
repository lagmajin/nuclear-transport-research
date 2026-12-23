// Exp100: automatic shoulder removal via mean-excess linearity, plus
// automatic GPD plateau selection, for the plane and volume sources.
// 3D 16x16x16 xyz periodic stop field (m_cert=24), S=5 x 2M = 10M histories.
// Mean-excess e(u)=E[W-u | W>u] is linear in u for a GPD tail with slope
// xi/(1-xi). Rule: scan thresholds downward and keep the widest region whose
// mean-excess is linear (R^2 >= 0.99 over a [k,10k] window); report the GPD and
// Hill estimates there and the GPD plateau median.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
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

int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 2000000;  // 5 x 2M = 10M
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp100: automatic shoulder removal (mean-excess linearity) + plateau selection\n";
    std::cout << "3D 16x16x16 xyz periodic, m_cert=24, S=5 x 2M = 10M histories per source\n";
    std::cout << "mean-excess e(u)=E[W-u|W>u] is linear for a GPD tail; R^2>=0.99 over [k,10k]\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    std::vector<double> F(static_cast<size_t>(m.size()), 0.0), R(static_cast<size_t>(m.size()), 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);
    const int N = static_cast<int>(m.size());

    struct Src { std::string name; int kind; };
    const std::vector<Src> srcs = {{"plane x=1", 1}, {"volume uniform", 2}};

    std::cout << "\n| source | k_sel | u_sel | mean-excess slope xi | GPD xi at u_sel | GPD CI | Hill at k_sel | Hill CI | GPD plateau median |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z)); }
        else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        std::uniform_int_distribution<int> pick(0, static_cast<int>(srcNodes.size()) - 1);
        std::vector<double> ws;
        ws.reserve(static_cast<size_t>(S * H));
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                const int start = srcNodes[pick(rng)];
                const double sc = runHistory(rng, m, F, start % g + 1, (start / g) % g + 1,
                                             start / (g * g) + 1);
                if (sc > 0.0) ws.push_back(sc);
            }
        }
        std::sort(ws.begin(), ws.end(), std::greater<double>());
        const int n = static_cast<int>(ws.size());
        // k grid and cumulative sums for mean-excess
        std::vector<int> kg;
        for (int k = 100; k <= n / 10; k = std::max(k + 1, static_cast<int>(k * 1.25))) kg.push_back(k);
        std::vector<double> cum(n + 1, 0.0);
        for (int i = 0; i < n; ++i) cum[i + 1] = cum[i] + ws[i];
        auto excess = [&](int k) { return (cum[k] - k * ws[k - 1]) / k; };  // E[W-u|W>u], u=ws[k-1]
        // linearity over [k, 10k]: R^2 of e vs u
        auto linearR2 = [&](int k) {
            std::vector<std::pair<double, double>> pts;  // (u, e)
            for (int kk : kg) {
                if (kk < k || kk > 10 * k) continue;
                pts.push_back({ws[kk - 1], excess(kk)});
            }
            const int np = static_cast<int>(pts.size());
            if (np < 6) return 0.0;
            double sx = 0, sy = 0, sxx = 0, sxy = 0;
            for (auto& p : pts) {
                sx += p.first; sy += p.second;
                sxx += p.first * p.first;
                sxy += p.first * p.second;
            }
            const double den = np * sxx - sx * sx;
            if (den <= 0.0) return 0.0;
            const double slope = (np * sxy - sx * sy) / den;
            const double inter = (sy - slope * sx) / np;
            double ssRes = 0, ssTot = 0;
            const double my = sy / np;
            for (auto& p : pts) {
                const double fit = inter + slope * p.first;
                ssRes += (p.second - fit) * (p.second - fit);
                ssTot += (p.second - my) * (p.second - my);
            }
            return (ssTot > 0.0) ? 1.0 - ssRes / ssTot : 0.0;
        };
        // widest linear region: largest k with R2>=0.99 (scan from small k up)
        int kSel = kg.front();
        double slopeSel = 0.0;
        for (int k : kg) {
            if (k > n / 1000) break;  // keep at least 0.1% exceedances for the fit
            if (linearR2(k) >= 0.99) kSel = k;
            else break;
        }
        {
            // slope at kSel for the implied xi
            std::vector<std::pair<double, double>> pts;
            for (int kk : kg) {
                if (kk < kSel || kk > 10 * kSel) continue;
                pts.push_back({ws[kk - 1], excess(kk)});
            }
            const int np = static_cast<int>(pts.size());
            double sx = 0, sy = 0, sxx = 0, sxy = 0;
            for (auto& p : pts) { sx += p.first; sy += p.second; sxx += p.first * p.first; sxy += p.first * p.second; }
            const double den = np * sxx - sx * sx;
            slopeSel = (np * sxy - sx * sy) / den;
        }
        const double xiMe = slopeSel / (1.0 + slopeSel);
        const double uSel = ws[kSel - 1];
        std::vector<double> y;
        for (int i = 0; i < kSel; ++i) y.push_back(ws[i] - uSel);
        GpdFit fit = gpdMle(y);
        const double seG = (1.0 + fit.xi) / std::sqrt(static_cast<double>(kSel));
        double sumLog = 0.0;
        for (int i = 0; i < kSel; ++i) sumLog += std::log(ws[i]);
        const double hill = (sumLog - kSel * std::log(ws[kSel])) / kSel;
        const double seH = hill / std::sqrt(static_cast<double>(kSel));
        // plateau median: GPD over k in [kSel/4, 4 kSel]
        std::vector<double> gpds;
        for (int kk : kg) {
            if (kk < kSel / 4 || kk > 4 * kSel) continue;
            std::vector<double> yy;
            for (int i = 0; i < kk; ++i) yy.push_back(ws[i] - ws[kk - 1]);
            gpds.push_back(gpdMle(yy).xi);
        }
        std::sort(gpds.begin(), gpds.end());
        const double median = gpds[gpds.size() / 2];
        std::cout << "| " << s.name << " | " << kSel << " | " << std::scientific
                  << std::setprecision(3) << uSel << std::fixed << " | " << std::setprecision(3)
                  << xiMe << " | " << fit.xi << " | [" << fit.xi - 1.96 * seG << ", "
                  << fit.xi + 1.96 * seG << "] | " << hill << " | [" << hill - 1.96 * seH
                  << ", " << hill + 1.96 * seH << "] | " << median << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- k_sel is the widest threshold with mean-excess R^2>=0.99 over [k,10k].\n";
    std::cout << "- 'mean-excess slope xi' is slope/(1+slope), the GPD shape implied by the\n";
    std::cout << "  mean-excess line.\n";
    std::cout << "- the plateau median is the GPD xi median over k in [k_sel/4, 4 k_sel].\n";
    return 0;
}
