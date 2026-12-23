// Exp049: reducing the m_pos certificate cost and an accept-from-field /
// reject-from-warm hybrid for the decision-mode rho certificate.
// Variants at 32x32 and 64x64: baseline, delayed first check, field probe
// (3 or 10 iterations) before falling back to the warm Perron vector.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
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

// Decision certificate with an iteration budget: stop when Collatz bounds
// settle rho vs decideAt, or after itMax iterations.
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
        if (any && static_cast<double>(hi) <= decideAt) {
            out.decided = true; out.accept = true;
            out.rhoLow = static_cast<double>(lo); out.rhoHigh = static_cast<double>(hi);
            break;
        }
        if (any && static_cast<double>(lo) >= decideAt) {
            out.decided = true; out.accept = false;
            out.rhoLow = static_cast<double>(lo); out.rhoHigh = static_cast<double>(hi);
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

// delay: first check at m_pos + max(8, m_pos/4) instead of m_pos.
// probe: iterations run from the current field before falling back to the
//        warm Perron vector (0 = no probe).
static ScanOut scan(const ModelG& m, double ratio, bool delay, int probe, double rhoTol) {
    const int N = m.gx * m.gy;
    ScanOut out;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    std::vector<long double> xd(N, 1.0L);
    int nextCheck = -1;
    const int cap = 64 * m.gx + 256;
    for (int k = 1; k <= cap; ++k) {
        jacobiStep(m, f, R);
        if (out.mPos < 0) {
            bool allPos = true;
            for (double v : f)
                if (!(v > 0.0)) { allPos = false; break; }
            if (allPos) {
                out.mPos = k;
                nextCheck = delay ? k + std::max(8, k / 4) : k;
            }
        }
        if (out.mPos >= 0 && k == nextCheck) {
            std::vector<std::vector<std::pair<int, double>>> rows;
            buildM2(m, f, rows);
            auto t0 = std::chrono::steady_clock::now();
            CertOut used;
            if (probe > 0) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certify(rows, N, xp, rhoTol, probe);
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
            out.log += " (" + std::to_string(k) + "," + std::to_string(used.iters) +
                       (used.decided ? (used.accept ? ",A" : ",R") : ",U") + ")";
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
    std::cout << "Exp049: reduce the m_pos certificate cost + accept-from-field/reject-from-warm hybrid\n";
    std::cout << "32x32 and 64x64 nonseparable barrier (x=0.625g, b=0.15), accept when rhoHigh<="
              << rhoTol << ", checkpoint ratio x1.25\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Variant { std::string name; bool delay; int probe; };
    const std::vector<Variant> variants = {
        {"baseline", false, 0},
        {"delay", true, 0},
        {"probe3", false, 3},
        {"probe10", false, 10},
        {"probe30", false, 30},
        {"delay+probe3", true, 3},
        {"delay+probe10", true, 10},
        {"delay+probe30", true, 30},
    };

    for (int g : {32, 64}) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = static_cast<int>(std::lround(0.625 * g)); m.b = 0.15;
        std::cout << "\n=== " << g << "x" << g << " ===\n";
        std::cout << "| variant | m_cert | calls | iterations | time (ms) | certified rho | log |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        const ScanOut base = scan(m, 1.25, false, 0, rhoTol);
        for (const Variant& v : variants) {
            ScanOut o = (v.name == "baseline") ? base : scan(m, 1.25, v.delay, v.probe, rhoTol);
            std::cout << "| " << v.name << " | " << o.mCert << " | " << o.calls << " | "
                      << o.iters << " | " << std::setprecision(1) << (o.us / 1000.0) << " | ["
                      << std::scientific << std::setprecision(4) << o.rhoLow << ","
                      << o.rhoHigh << "]" << std::fixed << " |" << o.log << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- delay starts the certificate at m_pos+max(8,m_pos/4) so the expensive first call\n";
    std::cout << "  is made on a smoother field (m_pos is unchanged as the support condition).\n";
    std::cout << "- probe runs a few power iterations from the field f; if the bounds decide there,\n";
    std::cout << "  the warm Perron call is skipped, otherwise it is paid after the probe.\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    std::cout << "- wall times vary between runs; iteration counts do not.\n";
    return 0;
}
