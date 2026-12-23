// Exp057: dimension-specific probe thresholds.
// Policy A: uniform 1.20 (Exp053 baseline). Policy B: uniform 1.50 (Exp055/056).
// Policy C: 1D -> 1.50, 2D/3D -> 1.20. Full Exp053 shape set; m_cert and
// certificate iterations per case, totals per dimension.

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
                        int budget) {
    CertOut out;
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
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
    return out;
}

static CertOut certifyFull(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, double decideAt,
                           int itMax = 40000) {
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
        if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
        if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
        long double gap = any ? (hi - lo) / hi : 0.0L;
        if (!restarted && it - lastGapIt > 400 && gap > 0.9L * lastGap) {
            for (long double& v : x) v = 1.0L;
            restarted = true; lastGap = 1e300L; lastGapIt = it;
        } else if (gap < 0.9L * lastGap) { lastGap = gap; lastGapIt = it; }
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
    std::string log;
};

static CertScan certScan(const Model& m, double rhoTol, double thresh) {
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
            const bool useProbe = (prevHi < thresh);
            CertOut used;
            if (useProbe) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certifyN(rows, N, xp, rhoTol, 40);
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
            {
                char buf[80];
                std::snprintf(buf, sizeof buf, " (%d,%d,%c,hi=%.3f)", k, used.iters,
                              used.decided ? (used.accept ? 'A' : 'R') : 'U', used.rhoHigh);
                out.log += buf;
            }
            if (used.decided && used.accept) {
                out.mCert = k;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

int main() {
    const double rhoTol = 0.95;
    std::cout << "Exp057: dimension-specific probe thresholds on the full shape set\n";
    std::cout << "probe 40, delay 1.25x, spacing x1.25, accept when rhoHigh<=" << rhoTol << "\n";
    std::cout << "policies: A = t1.20 uniform, B = t1.50 uniform, C = 1D t1.50 / 2D+3D t1.20\n";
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

    std::cout << "\n| case | dim | m_cert | A: t1.20 | B: t1.50 | C: dim-specific |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    double totA[4] = {0, 0, 0, 0}, totB[4] = {0, 0, 0, 0}, totC[4] = {0, 0, 0, 0};
    for (const Case& c : cases) {
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.b = 0.15;
        CertScan a = certScan(m, rhoTol, 1.20);
        CertScan bb = certScan(m, rhoTol, 1.50);
        CertScan cc = certScan(m, rhoTol, (c.dim == 1) ? 1.50 : 1.20);
        totA[c.dim] += static_cast<double>(a.iters);
        totB[c.dim] += static_cast<double>(bb.iters);
        totC[c.dim] += static_cast<double>(cc.iters);
        std::cout << "| " << c.name << " | " << c.dim << "D | " << a.mCert << " | " << a.iters
                  << " | " << bb.iters << " | " << cc.iters << " |\n";
    }
    std::cout << "\ntotals by policy (1D / 2D / 3D / all):\n";
    for (int pol = 0; pol < 3; ++pol) {
        const double* t = (pol == 0) ? totA : (pol == 1) ? totB : totC;
        std::cout << "  " << (pol == 0 ? "A t1.20" : pol == 1 ? "B t1.50" : "C dim-specific")
                  << ": " << std::setprecision(0) << t[1] << " / " << t[2] << " / " << t[3]
                  << " / " << (t[1] + t[2] + t[3]) << "\n";
    }
    std::cout << "\nC vs B: " << std::setprecision(4)
              << (totC[1] + totC[2] + totC[3]) / (totB[1] + totB[2] + totB[3])
              << ", C vs A: " << (totC[1] + totC[2] + totC[3]) / (totA[1] + totA[2] + totA[3])
              << "\n";

    std::cout << "\n=== logs of the 2D regressions under t1.50 ===\n";
    for (const Case& c : cases) {
        if (c.name != "2D 32x64" && c.name != "2D 96x64") continue;
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.b = 0.15;
        std::cout << c.name << " t1.20:" << certScan(m, rhoTol, 1.20).log << "\n";
        std::cout << c.name << " t1.50:" << certScan(m, rhoTol, 1.50).log << "\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- m_cert must be identical for all three policies (same checkpoint grid and\n";
    std::cout << "  accept condition); only probe usage differs.\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
