// Exp078: Hill estimator with asymptotic confidence intervals and an
// automatic k-selection rule (MSE proxy), applied to the 2D 32x32 field
// ladder with and without the RR/splitting window (W=f [0.1,4]).
// Tests whether the window lowers the tail index xi below 0.5
// (E[W^2] finite iff xi < 0.5).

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

static std::vector<double> solveLinear(int N, std::vector<double> A, std::vector<double> b) {
    auto at = [&](int i, int j) -> double& { return A[static_cast<size_t>(i) * N + j]; };
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(at(col, col));
        for (int r = col + 1; r < N; ++r) {
            double v = std::fabs(at(r, col));
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) {
            for (int c = col; c < N; ++c) std::swap(at(piv, c), at(col, c));
            std::swap(b[piv], b[col]);
        }
        double diag = at(col, col);
        if (std::fabs(diag) < 1e-15) continue;
        for (int r = col + 1; r < N; ++r) {
            double factor = at(r, col) / diag;
            if (factor == 0.0) continue;
            for (int c = col; c < N; ++c) at(r, c) -= factor * at(col, c);
            b[r] -= factor * b[col];
        }
    }
    std::vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < N; ++j) sum -= at(i, j) * x[j];
        if (std::fabs(at(i, i)) > 1e-15) x[i] = sum / at(i, i);
    }
    return x;
}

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

struct HillOut {
    double xi = 0.0, se = 0.0, lo = 0.0, hi = 0.0;
    int k = 0;
    long long nPos = 0;
};

// Hill xi_k with a MSE-proxy k-selection:
//   mse(k) = (xi(k) - xi(k/2))^2 + xi(k)^2 / k,  k on a log grid.
// Asymptotic 95% CI: xi +/- 1.96 * xi / sqrt(k).
static HillOut hill(std::vector<double> w) {
    HillOut out;
    w.erase(std::remove_if(w.begin(), w.end(), [](double v) { return !(v > 0.0); }), w.end());
    out.nPos = static_cast<long long>(w.size());
    if (w.size() < 100) return out;
    std::sort(w.begin(), w.end(), std::greater<double>());
    const int n = static_cast<int>(w.size());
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

// one history with optional window; returns the score
static double runHistory(std::mt19937_64& rng, const ModelG& m,
                         const std::vector<double>& I, const std::vector<double>& W,
                         double wRef, double alpha, double beta, int sx, int sy) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, 1.0});
    double score = 0.0;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            double w = p.w * m.s(p.x, p.y);
            double imp[4];
            if (p.x == 1) imp[0] = 0.0; else imp[0] = I[IDXg(p.x - 1, p.y, m.gx)];
            if (p.x == m.gx) imp[1] = 1.0; else imp[1] = I[IDXg(p.x + 1, p.y, m.gx)];
            if (p.y == 1) imp[2] = 0.0; else imp[2] = I[IDXg(p.x, p.y - 1, m.gx)];
            if (p.y == m.gy) imp[3] = 0.0; else imp[3] = I[IDXg(p.x, p.y + 1, m.gx)];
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
            int nx = p.x, ny = p.y;
            if (dir == 0) nx = p.x - 1;
            else if (dir == 1) nx = p.x + 1;
            else if (dir == 2) ny = p.y - 1;
            else ny = p.y + 1;
            if (nx == 0 || ny == 0 || ny == m.gy + 1) break;
            if (nx == m.gx + 1) { score += w; break; }
            if (alpha > 0.0) {
                const double pred = w * W[IDXg(nx, ny, m.gx)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k) st.push_back({nx, ny, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.w = w;
        }
    }
    return score;
}

int main() {
    const int g = 32;
    const int S = 5;
    const long long H = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp078: Hill with CI + k-selection; 2D 32x32 ladder, analog vs window\n";
    std::cout << "xi with 95% asymptotic CI (xi +/- 1.96 xi/sqrt(k)); E[W^2] finite iff xi<0.5\n";
    std::cout << "S=" << S << " x H=" << H << " histories per (field, variant)\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    m.bx = 20;
    const int N = g * g;

    // exact adjoint T (dense)
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int y = 1; y <= g; ++y)
        for (int x = 1; x <= g; ++x) {
            int i = IDXg(x, y, g);
            double si = m.s(x, y);
            atT(i, i) = 1.0;
            if (x > 1) atT(i, IDXg(x - 1, y, g)) -= si / 4.0;
            if (x == g) bvec[i] += si / 4.0;
            else atT(i, IDXg(x + 1, y, g)) -= si / 4.0;
            if (y > 1) atT(i, IDXg(x, y - 1, g)) -= si / 4.0;
            if (y < g) atT(i, IDXg(x, y + 1, g)) -= si / 4.0;
        }
    std::vector<double> T = solveLinear(N, AT, bvec);

    // field ladder
    std::vector<int> ms = {32, 49, 56, 66, 79, 91};
    std::vector<std::pair<std::string, std::vector<double>>> fields;
    {
        std::vector<double> f(N, 0.0), R(N, 0.0);
        int cur = 0;
        for (int mm : ms) {
            while (cur < mm) { jacobiStep(m, f, R); ++cur; }
            fields.push_back({"m=" + std::to_string(mm), f});
        }
        fields.push_back({"exact", T});
    }

    std::cout << "\n| field | variant | positives | k* | xi | 95% CI | xi<0.5? |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    for (const auto& fd : fields) {
        for (int vi = 0; vi < 2; ++vi) {
            const bool win = (vi == 1);
            std::vector<double> ws;
            ws.reserve(static_cast<size_t>(S * H));
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                for (long long h = 0; h < H; ++h)
                    ws.push_back(runHistory(rng, m, fd.second, fd.second,
                                            fd.second[IDXg(sx, sy, g)], win ? alpha : 0.0,
                                            win ? beta : 0.0, sx, sy));
            }
            HillOut ho = hill(ws);
            std::cout << "| " << fd.first << " | " << (win ? "window" : "analog") << " | "
                      << ho.nPos << " | " << ho.k << " | " << std::setprecision(3) << ho.xi
                      << " | [" << ho.lo << ", " << ho.hi << "] | "
                      << ((ho.hi < 0.5) ? "yes" : (ho.lo > 0.5 ? "no" : "undecided")) << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- Hill xi_k = mean_{i<k} log(W_(i)/W_(k)) over positive weights sorted descending.\n";
    std::cout << "- k* minimizes the MSE proxy (xi(k)-xi(k/2))^2 + xi(k)^2/k on a log grid.\n";
    std::cout << "- the asymptotic CI ignores Hill bias; 'undecided' means the CI straddles 0.5.\n";
    std::cout << "- the window is mean-preserving; it changes the weight distribution and hence xi.\n";
    return 0;
}
