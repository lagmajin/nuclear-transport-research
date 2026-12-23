// Exp059: certified rule in 3D with a multiple-barrier medium, plus
// heavy-tail pre-detection (weight quantiles) on the stopped fields.
// 3D 16x16x16, single barrier {10} vs double {6,10}, b=0.15.
// Fields validated per case: m=32 (divergent regime), m(1e-6), m_cert.
// One field is additionally sampled with 4x the histories to test whether
// the sample variance grows with H (a divergence signature).

#include <algorithm>
#include <array>
#include <chrono>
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
    int dim = 3;
    int dirs = 6;
    std::vector<int> bx{10};
    double b = 0.15;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        for (int p : bx)
            if (x == p) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline bool inDomain(const Model& m, int x, int y, int z) {
    return x >= 1 && x <= m.gx && y >= 1 && y <= m.gy && z >= 1 && z <= m.gz;
}
static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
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
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (inDomain(m, nx, ny, nz)) sum += f[nodeIndex(m, nx, ny, nz)];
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
static std::vector<double> fieldAt(const Model& m, int steps) {
    std::vector<double> f(m.size(), 0.0), R(m.size(), 0.0);
    for (int k = 0; k < steps; ++k) jacobiStep(m, f, R);
    return f;
}

static double supportMinQ(const Model& m, const std::vector<double>& F) {
    double minQ = 1e300;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                double imp[6];
                bool req[6];
                for (int d = 0; d < m.dirs; ++d) {
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (!inDomain(m, nx, ny, nz)) {
                        imp[d] = (d == 1) ? 1.0 : 0.0;
                        req[d] = (d == 1);
                    } else {
                        imp[d] = std::max(F[nodeIndex(m, nx, ny, nz)], 0.0);
                        req[d] = true;
                    }
                }
                double sumPos = 0.0;
                for (int d = 0; d < m.dirs; ++d) sumPos += imp[d];
                for (int d = 0; d < m.dirs; ++d) {
                    if (!req[d]) continue;
                    const double q = (sumPos > 0.0) ? imp[d] / sumPos : 1.0 / m.dirs;
                    minQ = std::min(minQ, q);
                }
            }
    return minQ;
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
                for (int d = 0; d < dirs; ++d) {
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (!inDomain(m, nx, ny, nz)) imp[d] = (d == 1) ? 1.0 : 0.0;
                    else imp[d] = std::max(F[nodeIndex(m, nx, ny, nz)], 0.0);
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (!inDomain(m, nx, ny, nz)) {
                        rhs[i] += fac * fac / q;  // exit
                        continue;
                    }
                    rows[i].push_back({static_cast<int>(nodeIndex(m, nx, ny, nz)),
                                       fac * fac / q});
                }
            }
}

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int iters = 0;
};

static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, double decideAt,
                           int itMax = 40000) {
    RhoResult out;
    if (static_cast<int>(x.size()) != N) x.assign(N, 1.0L);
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
        out.rho = out.rhoHigh;
        if (decideAt > 0.0) {
            if (any && out.rhoHigh <= decideAt) break;
            if (any && out.rhoLow >= decideAt) break;
        } else if (any && (hi - lo) <= 1e-9L * hi) {
            break;
        }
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
    long long iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int acceptProbe = 0;
};

// Certified rule (3D policy): delay 1.25x, spacing 1.25, probe 40 gated at
// previous upper bound < 1.20, accept when rhoHigh <= 0.95.
static CertScan certScan(const Model& m) {
    const double rhoTol = 0.95;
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
            RhoResult used;
            int probeUsed = 0;
            if (prevHi < 1.20) {
                std::vector<long double> xp(f.begin(), f.end());
                RhoResult cp = rhoOfRows(rows, N, xp, rhoTol, 40);
                probeUsed = cp.iters;
                out.iters += cp.iters;
                bool decided = (cp.rhoHigh <= rhoTol) || (cp.rhoLow >= rhoTol);
                if (decided) used = cp;
                else {
                    RhoResult cw = rhoOfRows(rows, N, xd, rhoTol);
                    out.iters += cw.iters;
                    used = cw;
                }
            } else {
                RhoResult cw = rhoOfRows(rows, N, xd, rhoTol);
                out.iters += cw.iters;
                used = cw;
            }
            prevHi = used.rhoHigh;
            if (used.rhoHigh <= rhoTol) {
                out.mCert = k;
                out.rhoLow = used.rhoLow;
                out.rhoHigh = used.rhoHigh;
                out.acceptProbe = probeUsed;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

struct Sample { double score; double w; };
static Sample dirClampSample(std::mt19937_64& rng, const Model& m, int x0, int y0, int z0,
                             const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0, z = z0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
        double imp[6];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[nodeIndex(m, x - 1, y, z)];
        if (x == m.gx) imp[1] = 1.0; else imp[1] = I[nodeIndex(m, x + 1, y, z)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[nodeIndex(m, x, y - 1, z)];
        if (y == m.gy) imp[3] = 0.0; else imp[3] = I[nodeIndex(m, x, y + 1, z)];
        if (z == 1) imp[4] = 0.0; else imp[4] = I[nodeIndex(m, x, y, z - 1)];
        if (z == m.gz) imp[5] = 0.0; else imp[5] = I[nodeIndex(m, x, y, z + 1)];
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
        int nx = x + DX[dir], ny = y + DY[dir], nz = z + DZ[dir];
        if (!inDomain(m, nx, ny, nz)) {
            if (nx == m.gx + 1) return {w, w};  // scored exit
            return {0.0, w};
        }
        x = nx; y = ny; z = nz;
    }
}

struct McResult {
    long long n = 0;
    long double mean = 0.0L, M2acc = 0.0L;
    double maxW = 0.0, q99 = 0.0, q999 = 0.0, topShare = 0.0;
};

static McResult mcField(const Model& m, const std::vector<double>& F,
                        int sx, int sy, int sz, int S, long long H,
                        std::uint64_t seedBase) {
    McResult out;
    std::vector<double> ws;
    ws.reserve(static_cast<size_t>(S * H));
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        long long coll = 0;
        for (long long h = 0; h < H; ++h) {
            Sample sp = dirClampSample(rng, m, sx, sy, sz, F, coll);
            ws.push_back(sp.score);
            const long double d = static_cast<long double>(sp.score) - out.mean;
            ++out.n;
            out.mean += d / static_cast<long double>(out.n);
            out.M2acc += d * (static_cast<long double>(sp.score) - out.mean);
        }
    }
    std::sort(ws.begin(), ws.end());
    if (!ws.empty()) {
        out.maxW = ws.back();
        out.q99 = ws[static_cast<size_t>(0.99 * (ws.size() - 1))];
        out.q999 = ws[static_cast<size_t>(0.999 * (ws.size() - 1))];
        const size_t nTop = std::max<size_t>(1, ws.size() / 1000);
        double tot = 0.0, top = 0.0;
        for (double w : ws) tot += w;
        for (size_t k = ws.size() - nTop; k < ws.size(); ++k) top += ws[k];
        out.topShare = (tot > 0.0) ? top / tot : 0.0;
    }
    return out;
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int g = 16;
    const int sx = g / 2, sy = g / 2, sz = g / 2;

    std::cout << "Exp059: certified rule in 3D with multiple barriers + heavy-tail pre-detection\n";
    std::cout << "3D 16x16x16, single barrier {10} vs double {6,10} (b=0.15), S=" << S
              << " x H=" << H << " MC per field\n";
    std::cout << "fields per case: m=32 (divergent regime), m(1e-6), m_cert; one field at H x4\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; std::vector<int> bx; };
    const std::vector<Case> cases = {{"single {10}", {10}}, {"double {6,10}", {6, 10}}};

    for (const Case& c : cases) {
        Model m;
        m.gx = g; m.gy = g; m.gz = g; m.dim = 3; m.dirs = 6;
        m.bx = c.bx;
        m.b = 0.15;
        const int N = static_cast<int>(m.size());
        const long long src = nodeIndex(m, sx, sy, sz);

        // exact adjoint T (dense)
        std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
        auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
        for (int z = 1; z <= g; ++z)
            for (int y = 1; y <= g; ++y)
                for (int x = 1; x <= g; ++x) {
                    int i = nodeIndex(m, x, y, z);
                    double si = m.s(x, y);
                    atT(i, i) = 1.0;
                    for (int d = 0; d < 6; ++d) {
                        int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                        if (!inDomain(m, nx, ny, nz)) continue;
                        atT(i, nodeIndex(m, nx, ny, nz)) -= si / 6.0;
                    }
                    bvec[i] = (x == g) ? si / 6.0 : 0.0;
                }
        std::vector<double> T = solveLinear(N, AT, bvec);
        const double tRef = T[src];

        CertScan cs = certScan(m);

        // m(1e-6)
        int m6 = -1;
        {
            std::vector<double> f(N, 0.0), R(N, 0.0);
            for (int k = 1; k <= 64 * g + 256; ++k) {
                jacobiStep(m, f, R);
                double me = 0.0;
                for (int i = 0; i < N; ++i) me = std::max(me, std::fabs(f[i] - T[i]));
                if (me < 1e-6) { m6 = k; break; }
            }
        }

        std::cout << "\n--- " << c.name << " (T_ref=" << std::scientific
                  << std::setprecision(5) << tRef << std::fixed << ") ---\n";
        std::cout << "  m_pos=" << cs.mPos << ", m_cert=" << cs.mCert << " (certified ["
                  << std::scientific << std::setprecision(4) << cs.rhoLow << ","
                  << cs.rhoHigh << "], probe " << cs.acceptProbe << ", cert iters "
                  << cs.iters << "), m(1e-6)=" << m6 << std::fixed << "\n";
        std::cout << "| field | minQ | rho | var_th | sd_MC | sd/sd_th | z | maxW/T_ref | q99/T | q99.9/T | top0.1% share |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";
        for (int mm : {32, m6, cs.mCert}) {
            if (mm <= 0) continue;
            std::vector<double> F = fieldAt(m, mm);
            double minQ = supportMinQ(m, F);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F, rows, rhs);
            std::vector<long double> x1(N, 1.0L);
            RhoResult rr = rhoOfRows(rows, N, x1, -1.0);
            double varTh = std::numeric_limits<double>::infinity();
            if (rr.rhoLow < 1.0) {
                std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
                for (int i = 0; i < N; ++i) {
                    A2[static_cast<size_t>(i) * N + i] = 1.0;
                    for (const auto& pr : rows[i])
                        A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
                }
                std::vector<double> u = solveLinear(N, A2, rhs);
                varTh = std::max(0.0, u[src] - tRef * tRef);
            }
            McResult mc = mcField(m, F, sx, sy, sz, S, H, baseSeed);
            long double varS = (mc.n > 1) ? mc.M2acc / static_cast<long double>(mc.n - 1) : 0.0L;
            bool zerovar = (varS <= 1e-25L * mc.mean * mc.mean);
            double sdMc = zerovar ? 0.0 : std::sqrt(static_cast<double>(varS));
            double z = zerovar ? 0.0
                              : static_cast<double>((mc.mean - tRef) /
                                                    std::sqrt(varS / static_cast<long double>(mc.n)));
            double sdTh = std::sqrt(varTh);
            double ratio = (!zerovar && sdTh > 0.0 && sdMc > 0.0) ? sdMc / sdTh : 0.0;
            std::cout << "| " << mm << (mm == cs.mCert ? " (cert)" : (mm == m6 ? " (1e-6)" : " (low)"))
                      << " | " << std::scientific << std::setprecision(2) << minQ << " | "
                      << std::setprecision(4) << rr.rho << " | ";
            if (std::isfinite(varTh)) std::cout << varTh;
            else std::cout << "inf";
            std::cout << " | " << sdMc << " | " << (zerovar ? 0.0 : ratio) << " | "
                      << std::setprecision(3) << z << " | " << mc.maxW / tRef << " | "
                      << mc.q99 / tRef << " | " << mc.q999 / tRef << " | " << mc.topShare
                      << std::fixed << " |\n";

            // H x4 check on the low field of the single-barrier case
            if (c.name == "single {10}" && mm == 32) {
                McResult m4 = mcField(m, F, sx, sy, sz, S, 4 * H, baseSeed);
                long double v4 = (m4.n > 1) ? m4.M2acc / static_cast<long double>(m4.n - 1) : 0.0L;
                std::cout << "| " << mm << " (Hx4) | - | - | - | "
                          << std::scientific << std::setprecision(3)
                          << std::sqrt(static_cast<double>(v4)) << std::fixed
                          << " | - | - | " << m4.maxW / tRef << " | " << m4.q99 / tRef
                          << " | " << m4.q999 / tRef << " | " << m4.topShare << " |\n";
                std::cout << "  Hx4 relvar=" << std::scientific << std::setprecision(3)
                          << static_cast<double>(v4) / (static_cast<double>(m4.mean) * static_cast<double>(m4.mean))
                          << " vs H1 relvar="
                          << static_cast<double>(varS) / (static_cast<double>(mc.mean) * static_cast<double>(mc.mean))
                          << std::fixed << "\n";
            }
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- heavy-tail indicators use the pooled MC weights W: max, 99%/99.9% quantiles and\n";
    std::cout << "  the share of the total weight carried by the top 0.1% of histories.\n";
    std::cout << "- the Hx4 row repeats the same field with 4x the histories: a growing sample\n";
    std::cout << "  variance with H is a divergence signature, a stable one supports finite variance.\n";
    std::cout << "- MC |z|<=3 at rho>=1 is a false positive (Exp046/047).\n";
    return 0;
}
