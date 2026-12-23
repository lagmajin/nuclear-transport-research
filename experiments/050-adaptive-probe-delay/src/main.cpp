// Exp050: accept-side certificate cost. Adaptive probe length driven by the
// previous certified upper bound, and a sweep of the first-check delay
// (1.1x / 1.25x / 1.5x of m_pos), at 32x32 and 64x64.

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

static void buildM2(const ModelG& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows) {
    int gx = m.gx, gy = m.gy, N = gx * gy;
    rows.assign(N, {});
    for (int y = 1; y <= gy; ++y)
        for (int x = 1; x <= gx; ++x) {
            int i = IDXg(x, y, gx);
            double imp[4];
            if (x == 1) imp[0] = 0.0; else imp[0] = std::max(F[IDXg(x - 1, y, gx)], 0.0);
            if (x == gx) imp[1] = 1.0; else imp[1] = std::max(F[IDXg(x + 1, y, gx)], 0.0);
            if (y == 1) imp[2] = 0.0; else imp[2] = std::max(F[IDXg(x, y - 1, gx)], 0.0);
            if (y == gy) imp[3] = 0.0; else imp[3] = std::max(F[IDXg(x, y + 1, gx)], 0.0);
            double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            double q[4];
            if (sumI > 0.0) { for (int d = 0; d < 4; ++d) q[d] = imp[d] / sumI; }
            else { for (int d = 0; d < 4; ++d) q[d] = 0.25; }
            double si = m.s(x, y);
            double fac = si * 0.25;
            for (int d = 0; d < 4; ++d) {
                if (q[d] <= 0.0) continue;
                double coeff = (fac * fac) / q[d];
                if (d == 0) { if (x > 1) rows[i].push_back({IDXg(x - 1, y, gx), coeff}); }
                else if (d == 1) { if (x < gx) rows[i].push_back({IDXg(x + 1, y, gx), coeff}); }
                else if (d == 2) { if (y > 1) rows[i].push_back({IDXg(x, y - 1, gx), coeff}); }
                else { if (y < gy) rows[i].push_back({IDXg(x, y + 1, gx), coeff}); }
            }
        }
}

struct CertOut {
    int iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    bool decided = false;
    bool accept = false;
};

// Decision certificate with an iteration budget; always reports the last
// Collatz bounds so the caller can adapt the probe length.
static CertOut certify(const std::vector<std::vector<std::pair<int, double>>>& rows,
                       int N, std::vector<long double>& x, double decideAt,
                       int itMax) {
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
        if (any && out.rhoHigh <= decideAt) {
            out.decided = true; out.accept = true;
            break;
        }
        if (any && out.rhoLow >= decideAt) {
            out.decided = true; out.accept = false;
            break;
        }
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

struct ScanOut {
    int mPos = -1, mCert = -1;
    int calls = 0;
    long long iters = 0;
    double us = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    std::string log;
};

// delayFactor: first check at ceil(delayFactor*m_pos).
// probeMode 0: no probe; 1: fixed 40; 2: adaptive - 40 if the previous
// certified upper bound was < 1.05, else 0.
static ScanOut scan(const ModelG& m, double ratio, double delayFactor, int probeMode,
                    double rhoTol) {
    const int N = m.gx * m.gy;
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
            int probeLen = 0;
            if (probeMode == 1) probeLen = 40;
            else if (probeMode == 2) probeLen = (prevHi < 1.05) ? 40 : 0;
            else if (probeMode == 3) probeLen = (prevHi < 1.10) ? 40 : 0;
            else if (probeMode == 4) probeLen = (prevHi < 1.20) ? 40 : 0;
            auto t0 = std::chrono::steady_clock::now();
            CertOut used;
            if (probeLen > 0) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certify(rows, N, xp, rhoTol, probeLen);
                out.iters += cp.iters;
                if (cp.decided) used = cp;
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
            auto t1 = std::chrono::steady_clock::now();
            out.us += std::chrono::duration<double, std::micro>(t1 - t0).count();
            ++out.calls;
            prevHi = used.rhoHigh;
            {
                char buf[80];
                std::snprintf(buf, sizeof buf, " (%d,%d,%c,hi=%.3f)", k, used.iters,
                              used.decided ? (used.accept ? 'A' : 'R') : 'U', used.rhoHigh);
                out.log += buf;
            }
            if (used.decided && used.accept) {
                out.mCert = k;
                out.rhoLow = used.rhoLow;
                out.rhoHigh = used.rhoHigh;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * ratio)));
        }
    }
    return out;
}

int main() {
    const double rhoTol = 0.95;
    std::cout << "Exp050: accept-side certificate cost (adaptive probe + delay sweep)\n";
    std::cout << "32x32 and 64x64 nonseparable barrier (x=0.625g, b=0.15), accept when rhoHigh<="
              << rhoTol << ", checkpoint ratio x1.25\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Variant { std::string name; double delay; int probe; };
    const std::vector<Variant> variants = {
        {"d=1.25 probe0", 1.25, 0},
        {"d=1.10 probe0", 1.10, 0},
        {"d=1.50 probe0", 1.50, 0},
        {"d=1.25 probe40", 1.25, 1},
        {"d=1.25 adaptive<1.05", 1.25, 2},
        {"d=1.25 adaptive<1.10", 1.25, 3},
        {"d=1.25 adaptive<1.20", 1.25, 4},
        {"d=1.10 adaptive<1.20", 1.10, 4},
        {"d=1.50 adaptive<1.20", 1.50, 4},
    };

    for (int g : {32, 64}) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = static_cast<int>(std::lround(0.625 * g)); m.b = 0.15;
        std::cout << "\n=== " << g << "x" << g << " ===\n";
        std::cout << "| variant | m_cert | calls | iterations | certified rho | log |\n";
        std::cout << "|---|---|---|---|---|---|\n";
        for (const Variant& v : variants) {
            ScanOut o = scan(m, 1.25, v.delay, v.probe, rhoTol);
            std::cout << "| " << v.name << " | " << o.mCert << " | " << o.calls << " | "
                      << o.iters << " | [" << std::scientific << std::setprecision(4)
                      << o.rhoLow << "," << o.rhoHigh << "]" << std::fixed << " |" << o.log
                      << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- adaptive probe: 40 iterations from the field only when the previous certified\n";
    std::cout << "  upper bound was below a threshold (1.05 / 1.10 / 1.20), else no probe.\n";
    std::cout << "- delay is the first-check factor of m_pos (1.25 = Exp049 delay).\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
