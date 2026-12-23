// Exp061: periodic boundaries extended - 2D with y-periodic faces and a 3D
// periodic box. Measures m_pos and m_cert with the certified rule
// (delay 1.25x, spacing 1.25, probe 40 gated at prev upper bound < 1.20,
// accept when rhoHigh <= 0.95) under each boundary condition.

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
    int gx = 32, gy = 32, gz = 1;
    int dim = 2;
    int dirs = 4;
    int bx = 20;
    double b = 0.15;
    bool px = false, py = false, pz = false;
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

// Resolve direction d from (x,y,z):
//  1 = in-domain neighbour (outIdx set), 0 = scored exit, -1 = lost (score 0).
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;  // detector plane on the +x side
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

static double supportMinQ(const Model& m, const std::vector<double>& F) {
    double minQ = 1e300;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                double imp[6];
                bool req[6];
                for (int d = 0; d < m.dirs; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) { imp[d] = std::max(F[o], 0.0); req[d] = true; }
                    else if (st == 0) { imp[d] = 1.0; req[d] = true; }
                    else { imp[d] = 0.0; req[d] = false; }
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

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int iters = 0;
    bool decided = false;
    bool accept = false;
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
            if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
            if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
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
                if (cp.decided) used = cp;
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
            if (used.decided && used.accept) {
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
        if (st[dir] == 0) return {w, w};
        if (st[dir] == -1) return {0.0, w};
        x = static_cast<int>(dst[dir] % m.gx) + 1;
        y = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
        z = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
    }
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;

    std::cout << "Exp061: periodic boundaries - y-periodic 2D and a 3D periodic box\n";
    std::cout << "certified rule: delay 1.25x, spacing 1.25, probe 40 gated at prev upper bound < 1.20,\n";
    std::cout << "accept when rhoHigh<=0.95; the +x move from x=gx always scores (detector plane)\n";
    std::cout << std::setprecision(6) << std::fixed;

    // ---------------- 2D 32x32 ----------------
    {
        const int g = 32;
        const int sx = g / 2, sy = g / 2;
        struct Case { std::string name; bool px, py; };
        const std::vector<Case> cases = {
            {"absorbing (baseline)", false, false},
            {"x periodic", true, false},
            {"y periodic", false, true},
            {"x+y periodic", true, true},
        };
        std::cout << "\n=== 2D 32x32 (N=" << g * g << ", barrier x=20, b=0.15) ===\n";
        std::cout << "| boundaries | T_ref | m_pos | m_cert | certified | probe | minQ(cert) | m(1e-6) | rho(1e-6) | MC at cert: sd 比, z, maxW/T_ref |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";
        for (const Case& c : cases) {
            Model m;
            m.gx = g; m.gy = g; m.gz = 1; m.dim = 2; m.dirs = 4;
            m.bx = 20; m.b = 0.15;
            m.px = c.px; m.py = c.py;
            const int N = g * g;

            std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
            auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
            for (int y = 1; y <= g; ++y)
                for (int x = 1; x <= g; ++x) {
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
            const double tRef = T[nodeIndex(m, sx, sy, 1)];

            CertScan cs = certScan(m);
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
            // rho at m(1e-6)
            std::vector<double> F6(N, 0.0), R6(N, 0.0);
            for (int k = 0; k < m6; ++k) jacobiStep(m, F6, R6);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F6, rows, rhs);
            std::vector<long double> x1(N, 1.0L);
            RhoResult r6 = rhoOfRows(rows, N, x1, -1.0);

            // MC at m_cert + theory
            std::vector<double> Fc(N, 0.0), Rc(N, 0.0);
            for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, Fc, Rc);
            buildM2(m, Fc, rows, rhs);
            double varTh = std::numeric_limits<double>::infinity();
            {
                std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
                for (int i = 0; i < N; ++i) {
                    A2[static_cast<size_t>(i) * N + i] = 1.0;
                    for (const auto& pr : rows[i])
                        A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
                }
                std::vector<double> u = solveLinear(N, A2, rhs);
                varTh = std::max(0.0, u[nodeIndex(m, sx, sy, 1)] - tRef * tRef);
            }
            long double mean = 0.0L, M2acc = 0.0L;
            long long n = 0;
            double maxW = 0.0;
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                long long coll = 0;
                for (long long h = 0; h < H; ++h) {
                    Sample sp = dirClampSample(rng, m, sx, sy, 1, Fc, coll);
                    maxW = std::max(maxW, sp.score);
                    ++n;
                    long double d = static_cast<long double>(sp.score) - mean;
                    mean += d / static_cast<long double>(n);
                    M2acc += d * (static_cast<long double>(sp.score) - mean);
                }
            }
            long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
            bool zerovar = (varS <= 1e-25L * mean * mean);
            double sdMc = zerovar ? 0.0 : std::sqrt(static_cast<double>(varS));
            double z = zerovar ? 0.0
                              : static_cast<double>((mean - tRef) /
                                                    std::sqrt(varS / static_cast<long double>(n)));
            double sdTh = std::sqrt(varTh);
            double ratio = (!zerovar && sdTh > 0.0 && sdMc > 0.0) ? sdMc / sdTh : 0.0;
            std::cout << "| " << c.name << " | " << std::scientific << std::setprecision(5)
                      << tRef << std::fixed << " | " << cs.mPos << " | " << cs.mCert
                      << " | [" << std::scientific << std::setprecision(4) << cs.rhoLow
                      << "," << cs.rhoHigh << "]" << std::fixed << " | " << cs.acceptProbe
                      << " | " << std::scientific << std::setprecision(2)
                      << supportMinQ(m, Fc) << std::fixed << " | " << m6 << " | "
                      << std::setprecision(4) << r6.rho
                      << " | " << (zerovar ? 0.0 : ratio) << ", " << std::setprecision(3)
                      << z << ", " << maxW / tRef << std::fixed << " |\n";
        }
    }

    // ---------------- 3D 16^3 ----------------
    {
        const int g = 16;
        struct Case { std::string name; bool px, py, pz; };
        const std::vector<Case> cases = {
            {"absorbing (baseline)", false, false, false},
            {"x periodic", true, false, false},
            {"y periodic", false, true, false},
            {"z periodic", false, false, true},
            {"xyz periodic", true, true, true},
        };
        std::cout << "\n=== 3D 16x16x16 (N=" << g * g * g << ", barrier x=10, b=0.15) ===\n";
        std::cout << "| boundaries | T_ref | m_pos | m_cert | certified | probe | minQ(cert) | m(1e-6) | rho(1e-6) |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        for (const Case& c : cases) {
            Model m;
            m.gx = g; m.gy = g; m.gz = g; m.dim = 3; m.dirs = 6;
            m.bx = 10; m.b = 0.15;
            m.px = c.px; m.py = c.py; m.pz = c.pz;
            const int N = g * g * g;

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
            const double tRef = T[nodeIndex(m, g / 2, g / 2, g / 2)];

            CertScan cs = certScan(m);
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
            std::vector<double> F6(N, 0.0), R6(N, 0.0);
            for (int k = 0; k < m6; ++k) jacobiStep(m, F6, R6);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F6, rows, rhs);
            std::vector<long double> x1(N, 1.0L);
            RhoResult r6 = rhoOfRows(rows, N, x1, -1.0);
            std::vector<double> Fmc(N, 0.0), Rmc(N, 0.0);
            for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, Fmc, Rmc);
            std::cout << "| " << c.name << " | " << std::scientific << std::setprecision(5)
                      << tRef << std::fixed << " | " << cs.mPos << " | " << cs.mCert
                      << " | [" << std::scientific << std::setprecision(4) << cs.rhoLow
                      << "," << cs.rhoHigh << "]" << std::fixed << " | " << cs.acceptProbe
                      << " | " << std::scientific << std::setprecision(2)
                      << supportMinQ(m, Fmc) << std::fixed
                      << " | " << m6 << " | " << std::setprecision(4) << r6.rho
                      << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the +x move from x=gx always scores; every other face wraps when periodic,\n";
    std::cout << "  otherwise it is absorbing with score 0.\n";
    std::cout << "- 2D cases are MC-validated at m_cert against the theoretical variance; 3D cases\n";
    std::cout << "  report the certified m_cert only (dense M2 variance would cost ~5 s per case).\n";
    std::cout << "- MC |z|<=3 at rho>=1 is a false positive (Exp046/047).\n";
    return 0;
}
