// Exp077: Hill tail-index estimate of the path-weight distribution as an
// H-independent divergence detector.
// 3D 16x16x16 xyz periodic, point source. Fields m=16 (rho=1.147, strongly
// divergent), m=20 (rho=1.0087, boundary), m=24 (0.9465, finite) and m=40
// (0.8829, light control). Hill xi for the top 0.1% / 1% / 10% weights:
// E[W^2] < inf iff xi < 0.5. Compared across H=10k/40k/160k for m=20/24.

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

struct TailOut {
    double maxW = 0.0, q999 = 0.0;
    double hill[3] = {0.0, 0.0, 0.0};  // top 0.1% / 1% / 10%
};

// Analog walk; Hill xi_k = mean_{i<k} log(W_(i)/W_(k)) with W sorted descending.
static TailOut tailHill(const Model& m, const std::vector<double>& F,
                        int S, long long H, std::uint64_t seedBase,
                        int sx, int sy, int sz) {
    TailOut out;
    std::vector<double> ws;
    ws.reserve(static_cast<size_t>(S * H));
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            std::uniform_real_distribution<double> U(0.0, 1.0);
            int x = sx, y = sy, z = sz;
            double w = 1.0, score = 0.0;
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
                if (st[dir] == 0) { score = w; break; }
                if (st[dir] == -1) break;
                x = static_cast<int>(dst[dir] % m.gx) + 1;
                y = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
                z = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            }
            ws.push_back(score);
        }
    }
    std::sort(ws.begin(), ws.end(), std::greater<double>());
    out.maxW = ws.front();
    out.q999 = ws[static_cast<size_t>(0.001 * (ws.size() - 1))];
    const double fr[3] = {0.001, 0.01, 0.10};
    for (int fi = 0; fi < 3; ++fi) {
        long long k = static_cast<long long>(fr[fi] * static_cast<double>(ws.size()));
        k = std::max<long long>(10, std::min<long long>(k, static_cast<long long>(ws.size()) - 1));
        if (ws[static_cast<size_t>(k)] <= 0.0) { out.hill[fi] = std::numeric_limits<double>::quiet_NaN(); continue; }
        double sum = 0.0;
        for (long long i = 0; i < k; ++i)
            sum += std::log(ws[static_cast<size_t>(i)] / ws[static_cast<size_t>(k)]);
        out.hill[fi] = sum / static_cast<double>(k);
    }
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    std::cout << "Exp077: Hill tail index as an H-independent divergence detector\n";
    std::cout << "3D 16x16x16 xyz periodic, point source, S=" << S
              << "; E[W^2] finite iff xi < 0.5\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = static_cast<int>(m.size());

    // exact adjoint T for T_ref
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int z = 1; z <= g; ++z)
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = nodeIndex(m, x, y, z);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                for (int d = 0; d < 6; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) atT(i, static_cast<int>(o)) -= si / 6.0;
                    else if (st == 0) bvec[i] += si / 6.0;
                }
            }
    std::vector<double> T = solveLinear(N, AT, bvec);
    const double tRef = T[nodeIndex(m, sx, sy, sz)];

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef << std::fixed
              << "\n\n| m | H | xi (0.1%) | xi (1%) | xi (10%) | maxW/T_ref | q99.9/T_ref |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    struct Run { int m; long long H; };
    const std::vector<Run> runs = {
        {16, 40000}, {20, 10000}, {20, 40000}, {20, 160000},
        {24, 10000}, {24, 40000}, {24, 160000}, {40, 40000},
    };
    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    for (const Run& r : runs) {
        while (cur < r.m) { jacobiStep(m, f, R); ++cur; }
        TailOut t = tailHill(m, f, S, r.H, baseSeed, sx, sy, sz);
        std::cout << "| " << r.m << " | " << (r.H / 1000) << "k | " << std::scientific
                  << std::setprecision(3) << t.hill[0] << " | " << t.hill[1] << " | "
                  << t.hill[2] << " | " << t.maxW / tRef << " | " << t.q999 / tRef
                  << std::fixed << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- Hill xi_k = mean_{i<k} log(W_(i)/W_(k)) over the k largest weights.\n";
    std::cout << "- xi >= 0.5 means the second moment is infinite (tail index <= 2);\n";
    std::cout << "  xi < 0.5 is consistent with finite variance.\n";
    std::cout << "- unlike maxW, xi is a tail-shape statistic and should be H-stable.\n";
    return 0;
}
