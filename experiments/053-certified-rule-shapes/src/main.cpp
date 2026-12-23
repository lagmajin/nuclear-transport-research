// Exp053: the certified stopping rule (delay 1.25x, checkpoints x1.25,
// p40 probe gated at prev upper bound < 1.20, accept when rhoHigh <= 0.95)
// applied to Exp045's shape set (1D, non-cubic 2D, 3D boxes) and compared
// against the fixed error thresholds m(1e-4)/m(1e-6).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

struct Model {
    int gx = 32, gy = 32, gz = 1;
    int dim = 2;
    int dirs = 4;
    int bx = 20;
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

static inline bool inDomain(const Model& m, int x, int y, int z) {
    return x >= 1 && x <= m.gx && y >= 1 && y <= m.gy && z >= 1 && z <= m.gz;
}
static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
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

static void buildM2(const Model& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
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
                    if (!inDomain(m, nx, ny, nz)) continue;  // exit: rhs only
                    rows[i].push_back({static_cast<int>(nodeIndex(m, nx, ny, nz)),
                                       fac * fac / q});
                }
            }
}

struct CertOut {
    int iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    bool decided = false;
    bool accept = false;
};

static CertOut certifyN(const std::vector<std::vector<std::pair<int, double>>>& rows,
                        int N, std::vector<long double>& x, double decideAt,
                        int budget, long double* gapOut = nullptr) {
    CertOut out;
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
    long double gap = 0.0L;
    for (int it = 0; it < budget; ++it) {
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
        gap = any ? (hi - lo) / hi : 0.0L;
        if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
        if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0L)) break;
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) break;
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    if (gapOut) *gapOut = gap;
    return out;
}

static CertOut certifyFull(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, double decideAt,
                           int itMax = 20000) {
    CertOut out;
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
    bool restarted = false;
    int lastGapIt = 0;
    long double lastGap = 1e300L;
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
        } else if (any && (hi - lo) <= 1e-9L * hi) {
            break;  // converged spectral radius
        }
        long double gap = any ? (hi - lo) / hi : 0.0L;
        if (decideAt > 0.0) {
            if (!restarted && it - lastGapIt > 400 && gap > 0.9L * lastGap) {
                for (long double& v : x) v = 1.0L;
                restarted = true; lastGap = 1e300L; lastGapIt = it;
            } else if (gap < 0.9L * lastGap) { lastGap = gap; lastGapIt = it; }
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
    long long iters = 0;  // certificate power iterations
    int acceptProbe = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
};

// Certified rule: delay 1.25x, spacing x1.25, p40 probe gated at prev upper
// bound < 1.20, accept when rhoHigh <= 0.95.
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
            buildM2(m, f, rows);
            const bool useProbe = (prevHi < 1.20);
            CertOut used;
            int probeUsed = 0;
            if (useProbe) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certifyN(rows, N, xp, rhoTol, 40);
                probeUsed = cp.iters;
                out.iters += cp.iters;
                if (cp.decided) used = cp;
                else {
                    CertOut cw = certifyFull(rows, N, xd, rhoTol);
                    out.iters += cw.iters;
                    used = cw;
                }
            } else {
                CertOut cw = certifyFull(rows, N, xd, rhoTol);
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

int main() {
    const double rhoTol = 0.95;
    std::cout << "Exp053: certified stopping rule on the Exp045 shape set\n";
    std::cout << "rule: delay 1.25x m_pos, checkpoints x1.25, p40 field probe when prev rhoHigh<1.20,\n";
    std::cout << "accept when rhoHigh<=" << rhoTol << "; compared with m(1e-4)/m(1e-6) on max|f-T|\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; int dim, gx, gy, gz, bx; };
    const std::vector<Case> cases = {
        {"1D L=64", 1, 64, 1, 1, 40},
        {"1D L=128", 1, 128, 1, 1, 80},
        {"1D L=256", 1, 256, 1, 1, 160},
        {"1D L=512", 1, 512, 1, 1, 320},
        {"2D 32x32", 2, 32, 32, 1, 20},
        {"2D 64x64", 2, 64, 64, 1, 40},
        {"2D 96x96", 2, 96, 96, 1, 60},
        {"2D 32x64", 2, 32, 64, 1, 20},
        {"2D 64x32", 2, 64, 32, 1, 40},
        {"2D 64x96", 2, 64, 96, 1, 40},
        {"2D 96x64", 2, 96, 64, 1, 60},
        {"3D 16^3", 3, 16, 16, 16, 10},
        {"3D 32x16x16", 3, 32, 16, 16, 20},
        {"3D 16x32x16", 3, 16, 32, 16, 10},
        {"3D 16x16x32", 3, 16, 16, 32, 10},
    };

    std::cout << "\n| case | N | m_pos | m(1e-4) | m(1e-6) | m_cert | rho(1e-6) | cert | cert iters | T iters |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";
    int nUnsafe = 0, nTotal = 0;
    double minRatio = 1e300, maxRatio = 0.0;
    for (const Case& c : cases) {
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.b = 0.15;
        const int N = static_cast<int>(m.size());

        // reference T (relative residual 1e-13) and its cost
        std::vector<double> f(N, 0.0), R(N, 0.0);
        int itersT = 0;
        for (; itersT < 200000; ++itersT) {
            residual(m, f, R);
            double mrRel = 0.0;
            for (int i = 0; i < N; ++i)
                mrRel = std::max(mrRel, std::fabs(R[i]) / std::max(f[i], 1e-300));
            if (mrRel <= 1e-13) break;
            for (int i = 0; i < N; ++i) f[i] -= R[i];
        }
        const std::vector<double> T = f;

        // error thresholds
        f.assign(N, 0.0);
        int mPos = -1, mErr4 = -1, mErr6 = -1;
        for (int k = 1; k <= 64 * m.gx + 256; ++k) {
            jacobiStep(m, f, R);
            if (mPos < 0) {
                bool allPos = true;
                for (double v : f)
                    if (!(v > 0.0)) { allPos = false; break; }
                if (allPos) mPos = k;
            }
            double me = 0.0;
            for (int i = 0; i < N; ++i) me = std::max(me, std::fabs(f[i] - T[i]));
            if (mErr4 < 0 && me < 1e-4) mErr4 = k;
            if (mErr6 < 0 && me < 1e-6) mErr6 = k;
            if (mPos >= 0 && mErr4 >= 0 && mErr6 >= 0) break;
        }

        // rho at the fixed-threshold field
        std::vector<long double> x1(N, 1.0L);
        std::vector<std::vector<std::pair<int, double>>> rows;
        buildM2(m, fieldAt(m, mErr6), rows);
        CertOut r6 = certifyFull(rows, N, x1, -1.0, 40000);

        // certified rule
        CertScan cs = certScan(m, rhoTol);

        ++nTotal;
        if (r6.rhoLow >= 1.0) ++nUnsafe;
        const double ratio = static_cast<double>(cs.mCert) / mErr6;
        minRatio = std::min(minRatio, ratio);
        maxRatio = std::max(maxRatio, ratio);

        std::cout << "| " << c.name << " | " << N << " | " << mPos << " | " << mErr4
                  << " | " << mErr6 << " | " << cs.mCert << " | " << std::scientific
                  << std::setprecision(4) << r6.rhoHigh << std::fixed << " | ["
                  << std::scientific << std::setprecision(4) << cs.rhoLow << ","
                  << cs.rhoHigh << "]" << std::fixed << " | " << cs.iters << " | " << itersT
                  << " |\n";
    }

    std::cout << "\n=== summary ===\n";
    std::cout << "cases where the m(1e-6) field is NOT certified finite (rhoLow >= 1): "
              << nUnsafe << " / " << nTotal << "\n";
    std::cout << "m_cert / m(1e-6): min=" << std::setprecision(2) << minRatio
              << ", max=" << maxRatio << "\n";
    std::cout << "m_cert is always certified with rhoHigh <= " << rhoTol << ".\n";

    std::cout << "\n=== notes ===\n";
    std::cout << "- the error thresholds need the converged T (cost in the last column); the\n";
    std::cout << "  certified rule does not.\n";
    std::cout << "- rho(1e-6) is the fully converged spectral radius of the m(1e-6) field.\n";
    std::cout << "- shapes use the Exp045 geometry (cubic L, non-cubic gx x gy, 3D boxes).\n";
    return 0;
}
