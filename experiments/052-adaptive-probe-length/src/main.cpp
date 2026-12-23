// Exp052: adaptive probe length for the accept-side certificate.
// The probe starts from the field f and runs in chunks of 10 iterations up to
// 40, extending only while the Collatz-Wielandt gap keeps narrowing.
// Compared against fixed p10 / p40 on 2D A/B/C at 32x32/64x64 and 3D 16^3 A.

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

// Runs the damped power iteration for `budget` iterations (or until the
// Collatz bounds decide rho vs decideAt). Returns the gap at the last
// iteration through `gapOut`.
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

// Full certificate with warm start and restart logic (as in Exp047-051).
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

// Probe with adaptive length: chunks of `chunk` iterations, extend while the
// Collatz gap keeps shrinking by at least a factor `shrink` per chunk.
static CertOut probeAdaptive(const std::vector<std::vector<std::pair<int, double>>>& rows,
                             int N, std::vector<long double>& x, double decideAt,
                             int& usedOut, int chunk = 10, int maxIt = 40,
                             double shrink = 0.9) {
    CertOut out;
    usedOut = 0;
    long double gapPrev = -1.0L;
    for (int done = 0; done < maxIt; done += chunk) {
        long double gap = 0.0L;
        CertOut part = certifyN(rows, N, x, decideAt, chunk, &gap);
        usedOut += part.iters;
        out = part;
        out.iters = usedOut;  // total probe iterations, not just the last chunk
        if (part.decided) return out;
        if (gapPrev >= 0.0L && gap > shrink * gapPrev) return out;  // not narrowing
        gapPrev = gap;
    }
    return out;
}

struct ScanOut {
    int mPos = -1, mCert = -1;
    int calls = 0;
    long long iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int acceptIters = 0;
    int acceptProbe = 0;  // probe iterations used at the accepting call
};

// mode 0: no probe; 1: fixed p10; 2: fixed p40; 3: adaptive 10->40 (shrink 0.9);
// mode 4: adaptive 10->40 (shrink 0.5).
static ScanOut scan(const Model& m, double ratio, double delayFactor, int mode,
                    double rhoTol) {
    const int N = static_cast<int>(m.size());
    ScanOut out;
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
                nextCheck = std::max(k + 1, static_cast<int>(std::ceil(delayFactor * k)));
            }
        }
        if (out.mPos >= 0 && k == nextCheck) {
            std::vector<std::vector<std::pair<int, double>>> rows;
            buildM2(m, f, rows);
            const bool useProbe = (mode != 0) && (prevHi < 1.20);
            CertOut used;
            int probeUsed = 0;
            if (useProbe) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp;
                if (mode == 3 || mode == 4) cp = probeAdaptive(rows, N, xp, rhoTol, probeUsed,
                                                              10, 40, (mode == 3) ? 0.9 : 0.5);
                else {
                    cp = certifyN(rows, N, xp, rhoTol, (mode == 1) ? 10 : 40);
                    probeUsed = cp.iters;
                }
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
            ++out.calls;
            prevHi = used.rhoHigh;
            if (used.decided && used.accept) {
                out.mCert = k;
                out.rhoLow = used.rhoLow;
                out.rhoHigh = used.rhoHigh;
                out.acceptIters = used.iters;
                out.acceptProbe = probeUsed;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * ratio)));
        }
    }
    return out;
}

int main() {
    const double rhoTol = 0.95;
    std::cout << "Exp052: adaptive probe length (10 -> 40 while the Collatz gap narrows)\n";
    std::cout << "accept when rhoHigh<=" << rhoTol
              << ", checkpoint ratio x1.25, first check at 1.25x m_pos, probe gated by prev upper bound < 1.20\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; int dim, gx, gy, gz, bx; double b; };
    const std::vector<Case> cases = {
        {"2D A 32x32", 2, 32, 32, 1, 20, 0.15},
        {"2D B 32x32", 2, 32, 32, 1, 12, 0.20},
        {"2D C 32x32", 2, 32, 32, 1, 24, 0.10},
        {"2D A 64x64", 2, 64, 64, 1, 40, 0.15},
        {"2D B 64x64", 2, 64, 64, 1, 24, 0.20},
        {"2D C 64x64", 2, 64, 64, 1, 48, 0.10},
        {"3D A 16x16x16", 3, 16, 16, 16, 10, 0.15},
    };

    for (const Case& c : cases) {
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.b = c.b;
        std::cout << "\n=== " << c.name << " (N=" << m.size() << ") ===\n";
        std::cout << "| variant | m_cert | calls | iterations | ratio | accept call | probe used at accept | certified |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        long long base = 0;
        for (int mode : {0, 1, 2, 3, 4}) {
            ScanOut o = scan(m, 1.25, 1.25, mode, rhoTol);
            if (mode == 0) base = o.iters;
            const char* nm = (mode == 0) ? "probe0" : (mode == 1) ? "p10" : (mode == 2)
                             ? "p40" : (mode == 3) ? "adaptive(10%)" : "adaptive(50%)";
            std::cout << "| " << nm << " | " << o.mCert << " | " << o.calls << " | " << o.iters
                      << " | " << std::setprecision(2)
                      << (base > 0 ? static_cast<double>(o.iters) / base : 1.0) << "x | "
                      << o.acceptIters << " | " << o.acceptProbe << " | ["
                      << std::scientific << std::setprecision(4) << o.rhoLow << ","
                      << o.rhoHigh << "]" << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- adaptive: probe chunks of 10 up to 40; extend only while the Collatz gap shrinks\n";
    std::cout << "  by at least 10% (or 50%) per chunk, otherwise fall back to the warm Perron vector.\n";
    std::cout << "- 'probe used at accept' counts probe iterations inside the accepting call.\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
