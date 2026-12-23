// Exp069: the combined window-activation criterion
// (certified rhoLow > 0.90 AND m_cert >= 1.25*m_pos) wired into the
// certified scan loop automatically, validated on 2D 32x32/64x64 A/B/C.
// End-to-end var*cost compared against always-on and never-on.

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
    long long iters = 0;
    long long tightIters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
};

// Certified rule (2D): delay 1.25x, spacing 1.25, p40 probe gated at prev
// upper bound < 1.20, accept when rhoHigh <= 0.95.
static CertScan certScan(const ModelG& m) {
    const double rhoTol = 0.95;
    const int N = m.gx * m.gy;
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
            CertOut used;
            int probeUsed = 0;
            if (prevHi < 1.20) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certify(rows, N, xp, rhoTol, 40);
                probeUsed = cp.iters;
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
            (void)probeUsed;
            prevHi = used.rhoHigh;
            if (used.decided && used.accept) {
                out.mCert = k;
                // tighten the bounds for the activation decision (1% gap is enough)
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

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const ModelG& m,
                          const std::vector<double>& I, const std::vector<double>& W,
                          double wRef, double alpha, double beta, int sx, int sy) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, 1.0});
    WalkOut out;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            ++out.cost;
            double w = p.w * m.s(p.x, p.y);
            double imp[4];
            if (p.x == 1) imp[0] = 0.0; else imp[0] = I[IDXg(p.x - 1, p.y, m.gx)];
            if (p.x == m.gx) imp[1] = 1.0; else imp[1] = I[IDXg(p.x + 1, p.y, m.gx)];
            if (p.y == 1) imp[2] = 0.0; else imp[2] = I[IDXg(p.x, p.y - 1, m.gx)];
            if (p.y == m.gy) imp[3] = 0.0; else imp[3] = I[IDXg(p.x, p.y + 1, m.gx)];
            double sumI = 0.0;
            for (int d = 0; d < 4; ++d) {
                if (imp[d] < 0.0) imp[d] = 0.0;
                sumI += imp[d];
            }
            int dir = 3;
            double q = 0.25;
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
                q = 0.25;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                for (int d = 0; d < 4; ++d) {
                    cum += imp[d];
                    if (r < cum) { dir = d; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
            }
            w *= 0.25 / q;
            int nx = p.x, ny = p.y;
            if (dir == 0) nx = p.x - 1;
            else if (dir == 1) nx = p.x + 1;
            else if (dir == 2) ny = p.y - 1;
            else ny = p.y + 1;
            if (nx == 0 || ny == 0 || ny == m.gy + 1) break;
            if (nx == m.gx + 1) { out.score += w; break; }
            if (alpha > 0.0) {
                const double pred = w * W[IDXg(nx, ny, m.gx)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k) st.push_back({nx, ny, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.w = w;
        }
    }
    return out;
}

struct McOut { double sd = 0.0, cost = 0.0, vc = 0.0, maxW = 0.0, mean = 0.0; };

static McOut runMc(const ModelG& m, const std::vector<double>& F,
                   const std::vector<double>& W, int S, long long H,
                   std::uint64_t seedBase, double alpha, double beta, int sx, int sy) {
    McOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    double maxW = 0.0;
    const double wRef = W[IDXg(sx, sy, m.gx)];
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            WalkOut wo = runHistory(rng, m, F, W, wRef, alpha, beta, sx, sy);
            cost += wo.cost;
            maxW = std::max(maxW, wo.score);
            ++n;
            long double d = static_cast<long double>(wo.score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(wo.score) - mean);
        }
    }
    const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.mean = static_cast<double>(mean);
    out.sd = std::sqrt(static_cast<double>(varS));
    out.cost = static_cast<double>(cost) / n;
    out.vc = static_cast<double>(varS) * out.cost;
    out.maxW = maxW;
    return out;
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp069: combined activation criterion (rhoLow>0.90 AND m_cert>=1.25*m_pos)\n";
    std::cout << "wired into the certified scan; 2D A/B/C at 32x32/64x64, S=" << S << " x H="
              << H << " histories\n";
    std::cout << "window W=f [0.1,4]; var*cost compared with always/never\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; int g, bx; };
    const std::vector<Case> cases = {
        {"2D 32x32 A", 32, 20}, {"2D 32x32 B", 32, 12}, {"2D 32x32 C", 32, 24},
        {"2D 64x64 A", 64, 40}, {"2D 64x64 B", 64, 24}, {"2D 64x64 C", 64, 48},
    };

    std::cout << "\n| case | m_pos | m_cert | certified (tightened) | tighten iters | activate | maxW/T | vc never | vc always | vc criterion | regret |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";
    for (const Case& c : cases) {
        ModelG m;
        m.gx = c.g; m.gy = c.g; m.bx = c.bx; m.b = 0.15;
        const int sx = c.g / 2, sy = c.g / 2;
        CertScan cs = certScan(m);
        // field at m_cert
        std::vector<double> f(m.gx * m.gy, 0.0), R(m.gx * m.gy, 0.0);
        for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, f, R);
        // combined criterion (certified lower bound, conservative)
        const bool activate = (cs.rhoLow > 0.90) && (cs.mCert >= 1.25 * cs.mPos);
        McOut never = runMc(m, f, f, S, H, baseSeed, 0.0, 0.0, sx, sy);
        McOut always = runMc(m, f, f, S, H, baseSeed, alpha, beta, sx, sy);
        McOut crit = activate ? always : never;
        const double ideal = std::min(never.vc, always.vc);
        std::cout << "| " << c.name << " | " << cs.mPos << " | " << cs.mCert << " | ["
                  << std::scientific << std::setprecision(4) << cs.rhoLow << ","
                  << cs.rhoHigh << "]" << std::fixed << " | " << cs.tightIters << " | "
                  << (activate ? "yes" : "no") << " | " << std::scientific
                  << std::setprecision(3) << never.maxW / never.mean << std::fixed
                  << " | " << std::scientific << never.vc << " | " << always.vc << " | "
                  << crit.vc << std::fixed << " | " << std::setprecision(3)
                  << crit.vc / ideal << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- activation uses the certified lower bound rhoLow > 0.90 (conservative).\n";
    std::cout << "- m_pos and the rho bounds come from the certificate itself: no extra cost.\n";
    std::cout << "- regret = criterion var*cost / min(never, always) for that field.\n";
    std::cout << "- var*cost = sample variance x mean particle steps per history.\n";
    return 0;
}
