// Exp103: distributed source in the x-periodic-only 3D medium.
// +x from x=gx scores, x=1 wraps, y/z faces absorb. Sources: point, plane x=1,
// volume-uniform. MC (S=5 x H=10k) vs the source-averaged theoretical variance
// E_src[u]-T_src^2 from the dense second-moment solve.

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
    bool px = true, py = false, pz = false;  // x periodic only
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

struct CertOut {
    int iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    bool decided = false;
    bool accept = false;
};

static CertOut certify(const std::vector<std::vector<std::pair<int, double>>>& rows,
                       int N, std::vector<long double>& x, double decideAt, int itMax,
                       double gapTol = -1.0) {
    CertOut out;
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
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
        out.iters = it + 1;
        out.rhoLow = any ? static_cast<double>(lo) : 0.0;
        out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
        if (decideAt > 0.0) {
            if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
            if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
        }
        if (gapTol > 0.0 && any && (hi - lo) <= static_cast<long double>(gapTol) * hi) break;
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

struct CertScan {
    int mPos = -1, mCert = -1;
    long long iters = 0, tightIters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
};

static CertScan certScan(const Model& m, double rhoTol) {
    const int N = static_cast<int>(m.size());
    CertScan out;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    std::vector<long double> xd(N, 1.0L);
    int nextCheck = -1;
    double prevHi = std::numeric_limits<double>::infinity();
    const int cap = 64 * m.gx + 256;
    for (int k = 1; k <= cap; ++k) {
        jacobiStep(m, f, R);
        if (out.mPos < 0) {
            bool allPos = true;
            for (double v : f)
                if (!(v > 0.0)) { allPos = false; break; }
            if (allPos) {
                out.mPos = k;
                nextCheck = std::max(k + 1, static_cast<int>(std::ceil(1.25 * k)));
            }
        }
        if (out.mPos >= 0 && k == nextCheck) {
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, f, rows, rhs);
            CertOut used;
            if (prevHi < 1.20) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certify(rows, N, xp, rhoTol, 40);
                out.iters += cp.iters;
                if (cp.decided) { used = cp; xd = xp; }
                else {
                    CertOut cw = certify(rows, N, xd, rhoTol, 20000);
                    out.iters += cw.iters;
                    used = cw;
                }
            } else {
                CertOut cw = certify(rows, N, xd, rhoTol, 20000);
                out.iters += cw.iters;
                used = cw;
            }
            prevHi = used.rhoHigh;
            if (used.decided && used.accept) {
                out.mCert = k;
                CertOut tight = certify(rows, N, xd, -1.0, 4000, 1e-2);
                out.tightIters = tight.iters;
                out.rhoLow = tight.rhoLow;
                out.rhoHigh = tight.rhoHigh;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

struct WalkOut { double score = 0.0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I, int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    double w = 1.0;
    WalkOut out;
    while (true) {
        w *= m.s(x, y);
        double imp[6];
        int st[6];
        long long dst[6];
        for (int d = 0; d < m.dirs; ++d) {
            dst[d] = 0;
            st[d] = stepResolve(m, x, y, z, d, dst[d]);
            if (st[d] == 1) imp[d] = I[dst[d]];
            else if (st[d] == 0) imp[d] = 1.0;
            else imp[d] = 0.0;
        }
        double sumI = 0.0;
        for (int d = 0; d < m.dirs; ++d) { if (imp[d] < 0.0) imp[d] = 0.0; sumI += imp[d]; }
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
        if (st[dir] == 0) { out.score += w; break; }
        if (st[dir] == -1) break;
        x = static_cast<int>(dst[dir] % m.gx) + 1;
        y = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
        z = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
    }
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double rhoTol = 0.95;

    std::cout << "Exp103: distributed source in the x-periodic-only 3D medium\n";
    std::cout << "3D 16x16x16 with the x direction periodic only; point source vs plane source (x=1, all y,z)\n";
    std::cout << "S=" << S << " x H=" << H << " MC per source, field at m_cert\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = static_cast<int>(m.size());
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    CertScan cs = certScan(m, rhoTol);
    std::vector<double> F(N, 0.0), R(N, 0.0);
    for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, F, R);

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

    // second moment u = (I-M2)^-1 rhs
    std::vector<std::vector<std::pair<int, double>>> rows;
    std::vector<double> rhs;
    buildM2(m, F, rows, rhs);
    std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
    for (int i = 0; i < N; ++i) {
        A2[static_cast<size_t>(i) * N + i] = 1.0;
        for (const auto& pr : rows[i]) A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
    }
    std::vector<double> u = solveLinear(N, A2, rhs);

    std::cout << "\nm_pos=" << cs.mPos << ", m_cert=" << cs.mCert << " (certified ["
              << std::scientific << std::setprecision(4) << cs.rhoLow << ","
              << cs.rhoHigh << "], tighten " << cs.tightIters << ", scan " << cs.iters
              << ")" << std::fixed << "\n";

    struct Src { std::string name; bool plane; };
    const std::vector<Src> srcs = {{"point (8,8,8)", false}, {"plane x=1 (all y,z)", true}};

    std::cout << "\n| source | nodes | T_src | var_th | mean/T_src | sd_MC | sd/sd_th | z | maxW/T_src |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.plane) {
            for (int z = 1; z <= g; ++z)
                for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z));
        } else {
            srcNodes.push_back(nodeIndex(m, sx, sy, sz));
        }
        const double pSrc = 1.0 / static_cast<double>(srcNodes.size());
        double tSrc = 0.0, uSrc = 0.0;
        for (int i : srcNodes) { tSrc += pSrc * T[i]; uSrc += pSrc * u[i]; }
        const double varTh = std::max(0.0, uSrc - tSrc * tSrc);

        long double mean = 0.0L, M2acc = 0.0L;
        long long n = 0;
        double maxW = 0.0;
        std::uniform_int_distribution<int> pickSrc(0, static_cast<int>(srcNodes.size()) - 1);
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                const int start = srcNodes[pickSrc(rng)];
                WalkOut wo = runHistory(rng, m, F, start % g + 1, (start / g) % g + 1,
                                        start / (g * g) + 1);
                maxW = std::max(maxW, wo.score);
                ++n;
                long double d = static_cast<long double>(wo.score) - mean;
                mean += d / static_cast<long double>(n);
                M2acc += d * (static_cast<long double>(wo.score) - mean);
            }
        }
        const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
        const double sdMc = std::sqrt(static_cast<double>(varS));
        const double z = static_cast<double>((mean - tSrc) /
                                             std::sqrt(varS / static_cast<long double>(n)));
        const double sdTh = std::sqrt(varTh);
        std::cout << "| " << s.name << " | " << srcNodes.size() << " | " << std::scientific
                  << std::setprecision(4) << tSrc << " | " << varTh << " | " << std::fixed
                  << std::setprecision(4) << static_cast<double>(mean) / tSrc << " | "
                  << std::scientific << std::setprecision(3) << sdMc << " | " << std::fixed
                  << std::setprecision(3) << sdMc / sdTh << " | " << z << " | "
                  << std::scientific << std::setprecision(3) << maxW / tSrc << std::fixed
                  << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- m_cert is source-independent (the M2 kernel depends only on the field).\n";
    std::cout << "- var_th = E_src[u] - T_src^2 with u = (I-M2)^-1 rhs (dense solve).\n";
    std::cout << "- maxW/T_src divides the analog max weight by the source-averaged T.\n";
    return 0;
}
