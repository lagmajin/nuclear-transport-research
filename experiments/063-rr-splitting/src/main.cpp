// Exp063: Russian roulette / splitting on the heavy-tailed 3D periodic stop.
// 3D 16x16x16 xyz-periodic field at m_cert (rho=0.9465). A weight window on the
// predicted score w*T(pos)/T_ref (mean-preserving split above beta, RR below
// alpha) is compared with the analog walk: variance, z, max weight, cost.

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
    int gx = 16, gy = 16, gz = 16;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    bool px = true, py = true, pz = true;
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
    if (nx < 1) { if (m.px) nx = m.gx; else return -1; }
    else if (nx > m.gx) { if (m.px) nx = 1; else return -1; }
    if (ny < 1) { if (m.py) ny = m.gy; else return -1; }
    else if (ny > m.gy) { if (m.py) ny = 1; else return -1; }
    if (nz < 1) { if (m.pz) nz = m.gz; else return -1; }
    else if (nz > m.gz) { if (m.pz) nz = 1; else return -1; }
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

struct RhoResult { double rho = 0.0, rhoLow = 0.0, rhoHigh = 0.0; };

static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, int itMax = 40000) {
    std::vector<long double> x(N, 1.0L), y(N, 0.0L);
    RhoResult out;
    for (int it = 0; it < itMax; ++it) {
        for (int i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
            y[i] = sum;
        }
        long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
        bool any = false;
        for (int i = 0; i < N; ++i) {
            if (!(x[i] > 0.0L)) continue;
            long double r = y[i] / x[i];
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            any = true;
        }
        out.rhoLow = any ? static_cast<double>(lo) : 0.0;
        out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
        out.rho = out.rhoHigh;
        if (any && (hi - lo) <= 1e-9L * hi) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0L)) break;
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) break;
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    return out;
}

struct WalkOut {
    double score = 0.0;
    long long cost = 0;
};

// One history: a stack of weighted particles. The weight window acts on the
// predicted score w*W(pos)/tRef (W = importance field, tRef = reference mean):
//   predicted > beta: split into ceil(pred/beta) copies of w/n (mean-preserving)
//   predicted < alpha: RR with survival pred/alpha, weight divided by it.
// alpha=0 disables both (analog biased walk).
static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I,
                          const std::vector<double>& W, double tRef,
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
                const double pred = w * W[nodeIndex(m, nx, ny, nz)] / tRef;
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
    const int g = 16;
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    std::cout << "Exp063: Russian roulette / splitting on the heavy-tailed 3D periodic stop\n";
    std::cout << "3D 16x16x16 xyz periodic, field at m_cert=24 (rho=0.9465), S=" << S
              << " x H=" << H << " histories per variant\n";
    std::cout << "window on the predicted score w*T(pos)/T_ref: split above beta, RR below alpha\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = g * g * g;

    // exact adjoint T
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
    const int mCert = 24;  // from Exp061/062

    // field at m_cert
    std::vector<double> F(N, 0.0), R(N, 0.0);
    for (int k = 0; k < mCert; ++k) jacobiStep(m, F, R);

    // theoretical variance at that field
    std::vector<std::vector<std::pair<int, double>>> rows;
    std::vector<double> rhs;
    buildM2(m, F, rows, rhs);
    double varTh = 0.0;
    {
        std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
        for (int i = 0; i < N; ++i) {
            A2[static_cast<size_t>(i) * N + i] = 1.0;
            for (const auto& pr : rows[i]) A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
        }
        std::vector<double> u = solveLinear(N, A2, rhs);
        varTh = std::max(0.0, u[nodeIndex(m, sx, sy, sz)] - tRef * tRef);
    }
    RhoResult rr = rhoOfRows(rows, N);
    std::cout << "field m_cert=" << mCert << ": rho=" << std::scientific << std::setprecision(4)
              << rr.rho << ", var_th=" << varTh << ", sd_th=" << std::sqrt(varTh)
              << ", T_ref=" << tRef << std::fixed << "\n";

    struct Var { std::string name; double alpha, beta; };
    const std::vector<Var> vars = {
        {"analog (no RR/split)", 0.0, 0.0},
        {"window [0.1, 2]", 0.1, 2.0},
        {"window [0.1, 4]", 0.1, 4.0},
        {"window [0.1, 10]", 0.1, 10.0},
        {"window [0.1, 30]", 0.1, 30.0},
        {"window [0.25, 4]", 0.25, 4.0},
        {"window [0.01, 100]", 0.01, 100.0},
    };

    std::cout << "\n| variant | mean/T_ref | sd | sd/sd_th | z | maxW/T_ref | mean cost | var*cost |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    for (const Var& v : vars) {
        long double mean = 0.0L, M2acc = 0.0L;
        long long n = 0, cost = 0;
        double maxW = 0.0;
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                WalkOut wo = runHistory(rng, m, F, T, tRef, v.alpha, v.beta, sx, sy, sz);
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
        const double z = static_cast<double>((mean - tRef) /
                                             std::sqrt(varS / static_cast<long double>(n)));
        const double ratio = std::sqrt(static_cast<double>(varS) / varTh);
        const double meanCost = static_cast<double>(cost) / n;
        std::cout << "| " << v.name << " | " << std::setprecision(4)
                  << static_cast<double>(mean) / tRef << " | " << std::scientific
                  << std::setprecision(3) << sd << " | " << ratio << " | "
                  << std::setprecision(3) << z << " | " << maxW / tRef << " | "
                  << std::fixed << std::setprecision(1) << meanCost << " | "
                  << std::scientific << std::setprecision(3) << static_cast<double>(varS) * meanCost
                  << std::fixed << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the window uses the exact adjoint T as the importance field; in production the\n";
    std::cout << "  approximate field f would be used instead.\n";
    std::cout << "- splitting and RR are mean-preserving by construction (weights w/n and w/p).\n";
    std::cout << "- cost is the number of weighted particle steps per history; var*cost measures\n";
    std::cout << "  efficiency at equal total work.\n";
    std::cout << "- MC |z|<=3 at rho>=1 is a false positive (Exp046/047).\n";
    return 0;
}
