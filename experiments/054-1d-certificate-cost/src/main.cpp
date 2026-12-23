// Exp054: certificate cost for long 1D cases.
// Sweeps the first-check delay (1.25/1.5/2.0 x m_pos), the checkpoint spacing
// (1.25/1.5/2.0), the probe length (40/100) and probe gating for the
// decision-mode rho certificate in 1D, L=128/256/512.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

struct Model1 {
    int gx = 128;
    int bx = 80;
    double b = 0.15;
    double a(int x) const { return 0.10 + ((x == bx) ? b : 0.0); }
    double s(int x) const { return 1.0 - a(x); }
};

static void residual(const Model1& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    for (int x0 = 0; x0 < m.gx; ++x0) {
        double sum = 0.0;
        if (x0 > 0) sum += f[x0 - 1];
        if (x0 < m.gx - 1) sum += f[x0 + 1];
        const double si = m.s(x0 + 1);
        const double Lf = f[x0] - (si / 2.0) * sum;
        const double bi = (x0 == m.gx - 1) ? (si / 2.0) : 0.0;
        R[x0] = Lf - bi;
    }
}
static void jacobiStep(const Model1& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

static void buildM2(const Model1& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows) {
    rows.assign(m.gx, {});
    for (int x0 = 0; x0 < m.gx; ++x0) {
        double imp[2];
        imp[0] = (x0 > 0) ? std::max(F[x0 - 1], 0.0) : 0.0;
        imp[1] = (x0 == m.gx - 1) ? 1.0 : std::max(F[x0 + 1], 0.0);
        const double sumI = imp[0] + imp[1];
        const double si = m.s(x0 + 1);
        const double fac = si / 2.0;
        for (int d = 0; d < 2; ++d) {
            if (imp[d] <= 0.0) continue;
            const double q = (sumI > 0.0) ? imp[d] / sumI : 0.5;
            int t = -1;
            if (d == 0 && x0 > 0) t = x0 - 1;
            if (d == 1 && x0 < m.gx - 1) t = x0 + 1;
            if (t < 0) continue;  // exit: rhs only
            rows[x0].push_back({t, fac * fac / q});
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

struct ScanOut {
    int mPos = -1, mCert = -1;
    int calls = 0;
    long long iters = 0;
    int acceptProbe = 0;
    int acceptIters = 0;
    double rhoHigh = 0.0;
    std::string log;
};

static ScanOut scan(const Model1& m, double delayFactor, double ratio,
                    int probeLen, double thresh, double rhoTol) {
    const int N = m.gx;
    ScanOut out;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    std::vector<long double> xd(N, 1.0L);
    int nextCheck = -1;
    double prevHi = std::numeric_limits<double>::infinity();
    const int cap = 16 * m.gx + 64;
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
            const bool useProbe = (probeLen > 0) && (thresh > 0.0) && (prevHi < thresh);
            CertOut used;
            int probeUsed = 0;
            if (useProbe) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certifyN(rows, N, xp, rhoTol, probeLen);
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
                out.acceptProbe = probeUsed;
                out.acceptIters = used.iters;
                out.rhoHigh = used.rhoHigh;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * ratio)));
        }
    }
    return out;
}

int main() {
    std::cout << "Exp054: certificate cost for long 1D cases (delay / spacing / probe / margin sweep)\n";
    std::cout << "1D chain, a=0.10 + barrier b=0.15 at x=0.625L, score at the right end\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Var { std::string name; double delay, ratio; int probe; double thresh; double tol; };
    const std::vector<Var> vars = {
        {"base d1.25 r1.25 p40", 1.25, 1.25, 40, 1.20, 0.95},
        {"d2.00", 2.00, 1.25, 40, 1.20, 0.95},
        {"r2.00", 1.25, 2.00, 40, 1.20, 0.95},
        {"always p40", 1.25, 1.25, 40, 1e300, 0.95},
        {"thresh 1.40 p40", 1.25, 1.25, 40, 1.40, 0.95},
        {"thresh 1.60 p40", 1.25, 1.25, 40, 1.60, 0.95},
        {"always p100", 1.25, 1.25, 100, 1e300, 0.95},
        {"margin 1.00", 1.25, 1.25, 40, 1.20, 1.00},
        {"always p40 + margin 1.00", 1.25, 1.25, 40, 1e300, 1.00},
    };

    for (int L : {128, 256, 512}) {
        Model1 m;
        m.gx = L;
        m.bx = static_cast<int>(std::lround(0.625 * L));
        std::cout << "\n=== 1D L=" << L << " (N=" << L << ", bx=" << m.bx << ") ===\n";
        std::cout << "| variant | m_cert | calls | iterations | ratio | accept call | probe at accept | log |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        long long base = 0;
        for (const Var& v : vars) {
            ScanOut o = scan(m, v.delay, v.ratio, v.probe, v.thresh, v.tol);
            if (v.name.find("base") != std::string::npos) base = o.iters;
            std::cout << "| " << v.name << " | " << o.mCert << " | " << o.calls << " | "
                      << o.iters << " | " << std::setprecision(2)
                      << (base > 0 ? static_cast<double>(o.iters) / base : 1.0) << "x | "
                      << o.acceptIters << " | " << o.acceptProbe << " |" << o.log << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- delay = first check as a factor of m_pos; ratio = checkpoint spacing.\n";
    std::cout << "- probe = 40 (or 100) iterations from the field when the previous upper bound\n";
    std::cout << "  is below the threshold (1.20, or always for 1e300).\n";
    std::cout << "- margin = accept threshold on rhoHigh (0.95 default, 1.00 = exact boundary).\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
