// Exp065: f-based RR/splitting window on further fields.
// Case 1: 2D 64x64 point source, field at m_cert=157.
// Case 2: 2D 32x32 line source (x=1,y=8..24) with aScale=2, field at m_cert=63.
// Window on pred = w*W(pos)/W(start) with W in {f, T}; var*cost and maxW/T_ref
// compared against the analog walk and the exact-T window.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct Model {
    int gx = 32, gy = 32, gz = 1;
    int dim = 2;
    int dirs = 4;
    int bx = 20;
    double b = 0.15;
    double aScale = 1.0;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        aa *= aScale;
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
    if (nx < 1 || nx > m.gx || ny < 1 || ny > m.gy || nz < 1 || nz > m.gz) return -1;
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

static void buildM2(const Model& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
    rhs.assign(N, 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double imp[6];
                int st[6];
                long long dst[6];
                for (int d = 0; d < dirs; ++d) {
                    dst[d] = 0;
                    st[d] = stepResolve(m, x, y, z, d, dst[d]);
                    if (st[d] == 1) imp[d] = std::max(F[dst[d]], 0.0);
                    else if (st[d] == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    const double coeff = fac * fac / q;
                    if (st[d] == 0) rhs[i] += coeff;
                    else if (st[d] == 1) rows[i].push_back({static_cast<int>(dst[d]), coeff});
                }
            }
}

struct WalkOut {
    double score = 0.0;
    long long cost = 0;
};

// Window on pred = w*W(pos)/W(start): split above beta, RR below alpha.
static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I,
                          const std::vector<double>& W, double wRef,
                          double alpha, double beta,
                          int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, sz, 1.0});
    WalkOut out;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            ++out.cost;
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
            if (stt[dir] == 0) { out.score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * W[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k)
                            st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;  // killed
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp065: f-based RR/splitting window on further fields\n";
    std::cout << "window on pred = w*W(pos)/W(start), W in {f, T}; S=" << S << " x H=" << H
              << " histories per variant\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case {
        std::string name;
        int gx, gy, mCert;
        bool lineSrc;
        double aScale;
    };
    const std::vector<Case> cases = {
        {"2D 64x64 point src", 64, 64, 157, false, 1.0},
        {"2D 32x32 line src aScale=2", 32, 32, 63, true, 2.0},
    };

    for (const Case& c : cases) {
        Model m;
        m.gx = c.gx; m.gy = c.gy; m.gz = 1; m.dim = 2; m.dirs = 4;
        m.bx = static_cast<int>(std::lround(0.625 * c.gx));
        m.aScale = c.aScale;
        const int N = c.gx * c.gy;

        std::vector<int> srcNodes;
        if (c.lineSrc) { for (int y = 8; y <= 24; ++y) srcNodes.push_back(nodeIndex(m, 1, y, 1)); }
        else srcNodes.push_back(nodeIndex(m, c.gx / 2, c.gy / 2, 1));
        const double pSrc = 1.0 / static_cast<double>(srcNodes.size());
        auto srcAvg = [&](const std::vector<double>& v) {
            double s = 0.0;
            for (int i : srcNodes) s += pSrc * v[i];
            return s;
        };

        // exact adjoint T (dense)
        std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
        auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
        for (int y = 1; y <= c.gy; ++y)
            for (int x = 1; x <= c.gx; ++x) {
                int i = nodeIndex(m, x, y, 1);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                for (int d = 0; d < 4; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, 1, d, o);
                    if (st == 1) atT(i, static_cast<int>(o)) -= si / 4.0;
                    else if (st == 0) bvec[i] += si / 4.0;
                }
            }
        std::vector<double> T = solveLinear(N, AT, bvec);
        const double tSrc = srcAvg(T);

        // field at m_cert
        std::vector<double> F(N, 0.0), R(N, 0.0);
        for (int k = 0; k < c.mCert; ++k) jacobiStep(m, F, R);

        // theoretical variance at the field
        std::vector<std::vector<std::pair<int, double>>> rows;
        std::vector<double> rhs;
        buildM2(m, F, rows, rhs);
        double varTh = 0.0;
        {
            std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
            for (int i = 0; i < N; ++i) {
                A2[static_cast<size_t>(i) * N + i] = 1.0;
                for (const auto& pr : rows[i])
                    A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
            }
            std::vector<double> u = solveLinear(N, A2, rhs);
            varTh = std::max(0.0, srcAvg(u) - tSrc * tSrc);
        }

        std::cout << "\n=== " << c.name << " (N=" << N << ", m_cert=" << c.mCert
                  << ", T_src=" << std::scientific << std::setprecision(4) << tSrc
                  << ", var_th=" << varTh << ")" << std::fixed << " ===\n";
        std::cout << "| variant | mean/T_src | sd | sd/sd_th | z | maxW/T_src | mean cost | var*cost |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";

        struct Var { std::string name; int useField; double alpha, beta; };
        const std::vector<Var> vars = {
            {"analog", 0, 0.0, 0.0},
            {"W=f [0.1,2]", 1, 0.1, 2.0},
            {"W=f [0.1,4]", 1, 0.1, 4.0},
            {"W=T [0.1,2]", 0, 0.1, 2.0},
        };
        for (const Var& v : vars) {
            long double mean = 0.0L, M2acc = 0.0L;
            long long n = 0, cost = 0;
            double maxW = 0.0;
            std::uniform_int_distribution<int> pickSrc(0, static_cast<int>(srcNodes.size()) - 1);
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                for (long long h = 0; h < H; ++h) {
                    const int start = srcNodes[pickSrc(rng)];
                    const std::vector<double>& W = v.useField ? F : T;
                    const double wRef = W[start];
                    WalkOut wo = runHistory(rng, m, F, W, wRef, v.alpha, v.beta,
                                            start % c.gx + 1, start / c.gx + 1, 1);
                    cost += wo.cost;
                    maxW = std::max(maxW, wo.score);
                    ++n;
                    long double d = static_cast<long double>(wo.score) - mean;
                    mean += d / static_cast<long double>(n);
                    M2acc += d * (static_cast<long double>(wo.score) - mean);
                }
            }
            const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
            const double sd = std::sqrt(static_cast<double>(varS));
            const double z = static_cast<double>((mean - tSrc) /
                                                 std::sqrt(varS / static_cast<long double>(n)));
            const double ratio = std::sqrt(static_cast<double>(varS) / varTh);
            const double meanCost = static_cast<double>(cost) / n;
            std::cout << "| " << v.name << " | " << std::setprecision(4)
                      << static_cast<double>(mean) / tSrc << " | " << std::scientific
                      << std::setprecision(3) << sd << " | " << ratio << " | "
                      << std::setprecision(3) << z << " | " << maxW / tSrc << " | "
                      << std::fixed << std::setprecision(1) << meanCost << " | "
                      << std::scientific << std::setprecision(3)
                      << static_cast<double>(varS) * meanCost << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- W=f uses the Jacobi field at m_cert; W=T is the exact adjoint reference.\n";
    std::cout << "- the window is scale-free (normalized by W at the history's start node).\n";
    std::cout << "- splitting and RR are mean-preserving by construction.\n";
    return 0;
}
