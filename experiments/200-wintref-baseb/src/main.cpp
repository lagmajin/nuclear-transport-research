// Exp199: absorption-scale (aScale) certification probe (Exp155b step b) on Exp186/Exp176 H=200k harness; observation-only, aScale=1.0 preserves behavior.
// 3D 16x16x16 xyz-periodic case (m_cert=24, maxW/T_ref=153), where the window
// has a measured payoff. Criterion: tightened rhoLow > 0.90 AND
// m_cert >= 1.25*m_pos -> window W=f [0.1,4]. Compares never/always/criterion.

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
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    double aScale = 1.0;  // Exp199: global multiplier on absorption a() (Exp155b probe); 1.0 = unchanged.
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa * aScale;  // Exp199: absorption-scale probe multiplier (1.0 = original).
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
// xyz periodic; +x from x=gx scores.
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) nx = m.gx; else if (nx > m.gx) nx = 1;
    if (ny < 1) ny = m.gy; else if (ny > m.gy) ny = 1;
    if (nz < 1) nz = m.gz; else if (nz > m.gz) nz = 1;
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
                    int rx = (nx < 1) ? m.gx : (nx > m.gx ? 1 : nx);
                    int ry = (ny < 1) ? m.gy : (ny > m.gy ? 1 : ny);
                    int rz = (nz < 1) ? m.gz : (nz > m.gz ? 1 : nz);
                    if (d == 1 && x == m.gx) imp[d] = 1.0;
                    else imp[d] = std::max(F[nodeIndex(m, rx, ry, rz)], 0.0);
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    nx = (nx < 1) ? m.gx : (nx > m.gx ? 1 : nx);
                    ny = (ny < 1) ? m.gy : (ny > m.gy ? 1 : ny);
                    nz = (nz < 1) ? m.gz : (nz > m.gz ? 1 : nz);
                    if (d == 1 && x == m.gx) continue;  // exit: rhs only
                    rows[i].push_back(
                        {static_cast<int>(nodeIndex(m, nx, ny, nz)), fac * fac / q});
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
    // Exp186 (Exp155b audit step a): diagnostic outcome label only. Recording does
    // NOT change activation control flow (fail-closed crit = activate ? always : never).
    // "accepted" is MC-verified on the known 3D field; rejected/undecided/no_positivity
    // terminal states are recorded for the future aScale/2D/1D firing harness (step b),
    // which is required to MC-verify those branches.
    const char* status = "pending";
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
            buildM2(m, f, rows);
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
                out.status = "accepted";
                break;
            } else if (used.decided && !used.accept) {
                // Exp186 diagnostics: definitive reject (rhoLow >= rhoTol). Record bounds/status
                // but do NOT early-break: M2(f_k) evolves with further Jacobi steps, so a reject at
                // this checkpoint is not proven permanent. Existing flow continues to nextCheck
                // exactly as before (no decision/control-flow change). Firing + MC verification of
                // this state needs the aScale/2D/1D harness (Exp155b step b).
                out.status = "rejected_rho_ge";
                out.rhoLow = used.rhoLow;
                out.rhoHigh = used.rhoHigh;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    // Exp186: classify terminal non-accepted states without changing any decision.
    if (out.status != nullptr && std::string(out.status) == "pending") {
        if (out.mPos < 0) out.status = "no_positivity";
        else if (out.mCert < 0) out.status = "undecided_or_cap";
    }
    return out;
}

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I, const std::vector<double>& W,
                          double wRef, double alpha, double beta, int sx, int sy, int sz
#ifdef WINDOW_WEIGHTED_START
                          , double initialWeight=1.0, double initialScore=0.0
#endif
                          ) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
#ifdef WINDOW_WEIGHTED_START
    st.push_back({sx, sy, sz, initialWeight});
#else
    st.push_back({sx, sy, sz, 1.0});
#endif
    WalkOut out;
#ifdef WINDOW_WEIGHTED_START
    out.score=initialScore;
#endif
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            ++out.cost;
            double w = p.w * m.s(p.x, p.y);
            double imp[6];
            int stt[6];
            long long dst[6];
            for (int d = 0; d < m.dirs; ++d) {
                dst[d] = 0;
                stt[d] = stepResolve(m, p.x, p.y, p.z, d, dst[d]);
                if (stt[d] == 1) imp[d] = I[dst[d]];
                else if (stt[d] == 0) imp[d] = 1.0;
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
            if (stt[dir] == 0) { out.score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * W[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k)
                            st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

struct McOut { double sd = 0.0, cost = 0.0, vc = 0.0, maxW = 0.0, mean = 0.0; };

static McOut runMc(const Model& m, const std::vector<double>& F,
                   const std::vector<double>& W, int S, long long H,
                   std::uint64_t seedBase, double alpha, double beta,
                   int sx, int sy, int sz) {
    McOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    double maxW = 0.0;
    const double wRef = W[nodeIndex(m, sx, sy, sz)];
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            WalkOut wo = runHistory(rng, m, F, W, wRef, alpha, beta, sx, sy, sz);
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

#ifndef WINDOW_KERNEL_ONLY
int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 200000;
    const std::uint64_t baseSeed = 20270101ULL;
    std::cout << "Exp200: base=" << baseSeed << " replay of Exp199 + paired timing\n";
    const int sx = g / 2, sy = g / 2, sz = g / 2;
    const double alpha = 0.1, beta = 4.0;
    const double rhoTol = 0.95;

    std::cout << "Exp199: aScale certification probe (Exp155b step b) on Exp186/Exp176 H=200k harness; baseline aScale=1.0 run then strong-side sweep.\n";
    std::cout << "3D 16x16x16 xyz periodic, window W=f [0.1,4], S=" << S << " x H=" << H
              << " histories per variant\n";
    std::cout << "criterion: tightened rhoLow>0.90 AND m_cert>=1.25*m_pos\n";
    std::cout << std::setprecision(6) << std::fixed;

    using clk = std::chrono::steady_clock;
    auto t0 = clk::now();
    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    CertScan cs = certScan(m, rhoTol);
    std::vector<double> f(m.size(), 0.0), R(m.size(), 0.0);
    for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, f, R);
    const bool activate = (cs.rhoLow > 0.90) && (cs.mCert >= 1.25 * cs.mPos);
    auto tSetup = clk::now();

    McOut never = runMc(m, f, f, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);
    auto tNever = clk::now();
    McOut always = runMc(m, f, f, S, H, baseSeed, alpha, beta, sx, sy, sz);
    auto tAlways = clk::now();
    const McOut& crit = activate ? always : never;
    const double ideal = std::min(never.vc, always.vc);

    const double setupMs = std::chrono::duration<double, std::milli>(tSetup - t0).count();
    const double mcNeverMs = std::chrono::duration<double, std::milli>(tNever - tSetup).count();
    const double mcWinMs = std::chrono::duration<double, std::milli>(tAlways - tNever).count();
    const double usPerRootNever = mcNeverMs * 1000.0 / (static_cast<double>(S) * H);
    const double usPerRootWin = mcWinMs * 1000.0 / (static_cast<double>(S) * H);

    std::cout << "\n| m_pos | m_cert | certified (tightened) | tighten iters | scan iters | activate |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    std::cout << "| " << cs.mPos << " | " << cs.mCert << " | [" << std::scientific
              << std::setprecision(4) << cs.rhoLow << "," << cs.rhoHigh << "]" << std::fixed
              << " | " << cs.tightIters << " | " << cs.iters << " | "
              << (activate ? "yes" : "no") << " |\n";

    std::cout << "\n| policy | mean/T_ref | maxW/T_ref | mean cost | var*cost | regret | gain vs never |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    auto row = [&](const std::string& nm, const McOut& o) {
        std::cout << "| " << nm << " | " << std::setprecision(4) << o.mean / never.mean
                  << " | " << std::scientific << std::setprecision(3) << o.maxW / never.mean
                  << std::fixed << " | " << std::setprecision(1) << o.cost << " | "
                  << std::scientific << o.vc << std::fixed << " | " << std::setprecision(3)
                  << o.vc / ideal << " | " << never.vc / o.vc << " |\n";
    };
    row("never (analog)", never);
    row("always (window)", always);
    row("criterion", crit);

    std::cout << "\n| stage timing | setup(field+rho cert) | MC analog | MC window |\n";
    std::cout << "|---|---|---|---|\n";
    std::cout << std::fixed;
    std::cout << "| wall ms | " << std::setprecision(1) << setupMs << " | " << mcNeverMs
              << " | " << mcWinMs << " |\n";
    std::cout << "| us/root-history | - | " << std::setprecision(3) << usPerRootNever
              << " | " << usPerRootWin << " |\n";
    std::cout << "| total incl setup (ms) | " << std::setprecision(1) << setupMs + mcNeverMs
              << " | " << setupMs + mcWinMs << " | - |\n";

    // ---- Exp199: absorption-scale certification probe (Exp155b step b) ----
    // Observation-only: reuse the existing, unchanged certScan/certify/buildM2/jacobi on a
    // fresh Model per scale. Maps rho bounds / CertScan status / iters vs absorption multiplier.
    // Strong-side scales only (aScale>=1): these lower rho and stay in the fast accepted regime.
    // Weaker/zero absorption approaches the rho~0.95 knife-edge / possible rho>=1 non-contraction,
    // where certify's long power-method fallback needs a dedicated iteration/time-bounded harness;
    // that reject/undecided firing is deliberately deferred (Exp155b step b proper, future Exp199+).
    {
        std::cout << "\n| === Exp199 aScale certification sweep (rhoTol=" << std::defaultfloat << std::setprecision(6) << rhoTol << std::fixed
                  << "; fresh Model per scale; certScan unchanged; weak-side near-threshold) === |\n";
        std::cout << "| aScale | mPos | mCert | status | rhoLow | rhoHigh | iters | tightIters |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        const double scales[] = {0.95, 0.90};
        for (double sc : scales) {
            Model pm;
            pm.aScale = sc;
            CertScan ps = certScan(pm, rhoTol);
            std::cout << "| " << sc << " | " << ps.mPos << " | " << ps.mCert
                      << " | " << (ps.status ? ps.status : "?")
                      << " | " << std::scientific << std::setprecision(4) << ps.rhoLow
                      << " | " << ps.rhoHigh << std::fixed
                      << " | " << ps.iters << " | " << ps.tightIters << " |\n";
        }
        std::cout << "| note: aScale>1 strengthens absorption (rho expected to decrease); "
                     "Exp199 weak-side near-threshold probe (mild aScale<1); extreme weak/zero absorption, rho>=1 non-contraction and 2D/1D reject/undecided firing still need a bounded iteration/time harness (future Exp189+). |\n";
    }

    // ---- Exp199: structural non-accept FIRING probe (Exp155b step b), CERT-ONLY ----
    // OBSERVATION-ONLY: fresh Model per variant, unchanged certScan/certify/buildM2/jacobi and
    // fail-closed activation. Sets only already-public fields (dirs/gz/gy/aScale/b/bx). Variants
    // are deliberately NOT passed to runMc: a non-accept leaves f=0 -> wRef=0 -> window pred=0/0
    // NaN, and gz/gy=1 invalidate the fixed source (8,8,8); certScan itself is source-free and
    // periodic self-wrap keeps collapsed-dimension indices in range. Goal: observe
    // rejected_rho_ge / undecided_or_cap / no_positivity / rho>=1, or honestly bound that the
    // additive sweep cannot fire (then the dedicated bounded harness is Exp199+ core work).
    {
        std::cout << "\n| === Exp199 structural firing probe (cert-only; rhoTol="
                  << std::defaultfloat << std::setprecision(6) << rhoTol << std::fixed
                  << "; certScan/activation unchanged; NO runMc on variants) === |\n";
        std::cout << "| variant | aScale | b | bx | dirs | gx/gy/gz | mPos | mCert | status | rhoLow | rhoHigh | iters | tightIters |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|---|---|---|---|\n";
        auto probe194 = [&](const char* nm, const Model& cm) {
            CertScan ps = certScan(cm, rhoTol);
            std::cout << "| " << nm << " | " << cm.aScale << " | " << cm.b << " | " << cm.bx
                      << " | " << cm.dirs << " | " << cm.gx << "/" << cm.gy << "/" << cm.gz
                      << " | " << ps.mPos << " | " << ps.mCert
                      << " | " << (ps.status ? ps.status : "?")
                      << " | " << std::scientific << std::setprecision(4) << ps.rhoLow
                      << " | " << ps.rhoHigh << std::fixed
                      << " | " << ps.iters << " | " << ps.tightIters << " |\n";
            std::cout.flush();
        };
        // fast 2D/1D / collapsed-dimension first (Exp067 coarse-2D rho=1.147 evidence; small N/edges),
        // then zero/weak absorption and barrier/exit edges.
        { Model pm; pm.dirs = 4;       probe194("2D dirs=4 xy-planes", pm); }
        { Model pm; pm.dirs = 2;       probe194("1D dirs=2 x-lines", pm); }
        { Model pm; pm.gz = 1;         probe194("quasi2D gz=1 self-wrap", pm); }
        { Model pm; pm.gy = 1;         probe194("quasi2D gy=1 self-wrap", pm); }
        { Model pm; pm.aScale = 0.0;   probe194("aScale=0 no-absorption", pm); }
        { Model pm; pm.aScale = 0.1;   probe194("aScale=0.1 weak-absorption", pm); }
        { Model pm; pm.b = 0.70;       probe194("b=0.70 strong-barrier", pm); }
        { Model pm; pm.bx = 16;        probe194("bx=16 exit-plane", pm); }
        { Model pm; pm.bx = 1;         probe194("bx=1 inlet", pm); }
        std::cout << "| note: cert-only observation; targets are rejected_rho_ge / undecided_or_cap / "
                     "no_positivity / rho>=1. Baseline accepted gain/vc printed above. If all variants "
                     "stay accepted, MC-verifying reject/undecided/rho>=1 needs a dedicated bounded "
                     "harness (guarded analog MC on f=0, source clamp for gz/gy=1, wall-clock deadline, "
                     "optional stepResolve exit topology) = Exp199+ core, not an additive parameter sweep. |\n";
    }

    // ---- Exp199: end-to-end fail-closed MC on a REJECTED field (Exp155b step b runtime close-out) ----
    // The cert-only structural probe above fired rejected_rho_ge at aScale=0/0.1 with mCert=-1 but did
    // not run MC on those variants (window always/alpha=0.1 on f=0 -> wRef=0 -> pred=0/0 NaN; degenerate
    // source). Here we verify the SAFE fail-closed runtime path on the aScale=0 reject field: activation
    // is false (mCert=-1 fails mCert>=1.25*mPos), production crit=activate?always:never selects analog
    // never, and analog runMc (alpha=beta=0) is f=0/wRef-safe because pred/wRef and the w/=ps boost live
    // only inside if(alpha>0) (skipped); F=0 sends interior steps to the uniform branch and the +x exit
    // has imp=1, so histories still score and terminate. Window always is deliberately NOT run on rf=0.
    // Additive/observation-only; certify/activation/runMc and the accepted baseline are unchanged.
    {
        std::cout << "\n| === Exp199 fail-closed end-to-end MC on rejected aScale=0 field (analog never only; window always deliberately NOT run on f=0) === |\n";
        Model rm;
        rm.aScale = 0.0;  // cert-only probe measured rejected_rho_ge, mCert=-1, rhoLow~0.9509, rhoHigh=1.000
        CertScan rc = certScan(rm, rhoTol);
        std::vector<double> rf(rm.size(), 0.0), rR(rm.size(), 0.0);
        for (int k = 0; k < rc.mCert; ++k) jacobiStep(rm, rf, rR);  // mCert=-1 -> 0 iters, rf stays 0
        const bool rActivate = (rc.rhoLow > 0.90) && (rc.mCert >= 1.25 * rc.mPos);
        const long long rN = static_cast<long long>(S) * H;
        McOut rNever = runMc(rm, rf, rf, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);  // analog alpha=0; f=0/wRef=0 safe
        const bool finiteAll = std::isfinite(rNever.mean) && std::isfinite(rNever.sd) &&
                               std::isfinite(rNever.cost) && std::isfinite(rNever.vc) &&
                               std::isfinite(rNever.maxW);
        std::cout << "| rejected field | status=" << (rc.status ? rc.status : "?")
                  << " mPos=" << rc.mPos << " mCert=" << rc.mCert
                  << " rhoLow=" << std::scientific << std::setprecision(4) << rc.rhoLow
                  << " rhoHigh=" << rc.rhoHigh << std::fixed
                  << " activate=" << (rActivate ? "true" : "false")
                  << " (expect false; mCert=-1 fail-closed -> crit=never/analog) |\n";
        std::cout << "| analog never MC on f=0 | histories=" << rN
                  << " mean=" << rNever.mean << " sd=" << rNever.sd
                  << " cost=" << rNever.cost << " vc=" << std::scientific << rNever.vc << std::fixed
                  << " maxW=" << rNever.maxW
                  << " finite=" << (finiteAll ? "yes" : "NO")
                  << " window always=SKIPPED (wRef=0/pred NaN guard; fail-closed selects never) |\n";
        std::cout.flush();
    }

    // ---- Exp199: fail-closed analog MC on a rejected field with a VALID first-moment importance ----
    // The zero-field fail-closed probe above used F=W=0 (worst-case liveness); its mean=1/6, sd=0 is the
    // degenerate uniform-exit artifact, not a transport estimate. Exp199 DECOUPLES the reject trigger
    // from zero importance: aScale=0.1 is a rejected field (cert-only probe: rejected_rho_ge, mCert=-1,
    // rhoLow~0.9506, rhoHigh~0.988, mPos=9) but still has nonzero absorption. The first-moment adjoint
    // importance is independent of the second-moment M2 window certification: certScan's positivity
    // wave jacobi-iterates its internal adjoint from 0 for mPos steps until all f>0. Re-derive that same
    // positive adjoint deterministically (no RNG; jacobiStep/residual only) and use it as F=W for the
    // analog never policy (alpha=beta=0). Window always stays SKIPPED: with valid F it would be finite
    // (no wRef=0 NaN), but activation is false because rho>=1 window variance is uncertified -- the real
    // fail-closed policy reason, not a numerical guard. Additive/observation-only; certify/activation/
    // runMc/stepResolve and the accepted baseline are unchanged.
    {
        std::cout << "\n| === Exp199 fail-closed analog on REJECTED aScale=0.1 with valid first-moment adjoint importance (window always SKIPPED: activation=false / rho>=1 uncertified) === |\n";
        Model rm6;
        rm6.aScale = 0.1;  // cert-only structural probe: rejected_rho_ge, mPos=9, mCert=-1
        CertScan rc6 = certScan(rm6, rhoTol);
        std::vector<double> vf(rm6.size(), 0.0), vR(rm6.size(), 0.0);
        for (int k = 0; k < rc6.mPos; ++k) jacobiStep(rm6, vf, vR);  // positivity-wave adjoint (mPos steps), matches certScan internal f
        const long long src6 = nodeIndex(rm6, sx, sy, sz);
        double vfMin = std::numeric_limits<double>::infinity();
        for (double v : vf) vfMin = std::min(vfMin, v);
        const double vfSrc = vf[src6];
        const bool vfPositive = (rc6.mPos > 0) && (vfSrc > 0.0) && (vfMin > 0.0);
        const bool rAct6 = (rc6.rhoLow > 0.90) && (rc6.mCert >= 1.25 * rc6.mPos);  // mCert=-1 -> false
        const long long rN6 = static_cast<long long>(S) * H;
        McOut rNev6 = runMc(rm6, vf, vf, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);  // analog never, valid importance, alpha=0
        const bool fin6 = std::isfinite(rNev6.mean) && std::isfinite(rNev6.sd) &&
                          std::isfinite(rNev6.cost) && std::isfinite(rNev6.vc) &&
                          std::isfinite(rNev6.maxW);
        const bool nonDeg6 = fin6 && (rNev6.sd > 0.0 || rNev6.maxW > rNev6.mean * 1.0001 ||
                                      std::fabs(rNev6.mean - 0.1667) > 1e-4);
        std::cout << "| rejected field | status=" << (rc6.status ? rc6.status : "?")
                  << " mPos=" << rc6.mPos << " mCert=" << rc6.mCert
                  << " rhoLow=" << std::scientific << std::setprecision(4) << rc6.rhoLow
                  << " rhoHigh=" << rc6.rhoHigh << std::fixed
                  << " activate=" << (rAct6 ? "true" : "false") << " (expect false) |\n";
        std::cout << "| valid adjoint importance | jacobiSteps=mPos=" << rc6.mPos
                  << " vfSrc=" << vfSrc << " vfMin=" << vfMin
                  << " positive=" << (vfPositive ? "yes" : "NO") << " |\n";
        std::cout << "| analog never MC valid-F | histories=" << rN6
                  << " mean=" << rNev6.mean << " sd=" << rNev6.sd
                  << " cost=" << rNev6.cost << " vc=" << std::scientific << rNev6.vc << std::fixed
                  << " maxW=" << rNev6.maxW
                  << " finite=" << (fin6 ? "yes" : "NO")
                  << " nonDegenerate=" << (nonDeg6 ? "yes" : "NO")
                  << " window always=SKIPPED (fail-closed: activate=false, rho>=1 window uncertified) |\n";
        std::cout.flush();
    }

    // ---- Exp199: converged first-moment adjoint importance on the rejected field (Exp154c/Exp155b production-F) ----
    // The minimal positivity-wave probe above used mPos~9 adjoint steps: strictly positive but tiny
    // interior/source magnitude -> extreme likelihood weights (large maxW/sd/vc). Exp199 tests the
    // constructive fix: iterate the SAME first-moment adjoint (undamped Jacobi/power, no RNG) a generous
    // fixed N_CONV steps, independent of the second-moment M2 window certification, on the same rejected
    // aScale=0.1 field, then run analog never (alpha=beta=0). The mean transport is substochastic via +x
    // leakage + absorption s=1-a>0, so first-moment power iteration is bounded/convergent (unlike the M2
    // variance operator that can rho>=1/reject); N_CONV is an experiment-side cap, not the certify 20000
    // fallback. Observation-only; jacobiStep/runMc/certScan/activation/stepResolve unchanged. Window
    // always stays SKIPPED (activate=false, rho>=1 window uncertified). If filled-in adjoint still yields
    // extreme weights, last-good retention / physical-uniform fallback F is the Exp199+ core design.
    {
        std::cout << "\n| === Exp199 converged first-moment adjoint on REJECTED aScale=0.1 (analog never; window always SKIPPED fail-closed) === |\n";
        Model rm7;
        rm7.aScale = 0.1;  // same rejected field as the minimal-wavefront probe: rejected_rho_ge, mPos=9, mCert=-1
        CertScan rc7 = certScan(rm7, rhoTol);
        const int N_CONV = 400;
        std::vector<double> vf7(rm7.size(), 0.0), vR7(rm7.size(), 0.0);
        for (int k = 0; k < N_CONV; ++k) jacobiStep(rm7, vf7, vR7);  // first-moment adjoint power/Jacobi (Pf+b), deterministic
        const long long src7 = nodeIndex(rm7, sx, sy, sz);
        double vfMin7 = std::numeric_limits<double>::infinity();
        for (double v : vf7) vfMin7 = std::min(vfMin7, v);
        const double vfSrc7 = vf7[src7];
        const bool pos7 = (vfSrc7 > 0.0) && (vfMin7 > 0.0);
        const bool act7 = (rc7.rhoLow > 0.90) && (rc7.mCert >= 1.25 * rc7.mPos);  // mCert=-1 -> false
        const long long rN7 = static_cast<long long>(S) * H;
        McOut rNev7 = runMc(rm7, vf7, vf7, S, H, baseSeed, 0.0, 0.0, sx, sy, sz);  // analog never, converged importance, alpha=0
        const bool fin7 = std::isfinite(rNev7.mean) && std::isfinite(rNev7.sd) &&
                          std::isfinite(rNev7.cost) && std::isfinite(rNev7.vc) &&
                          std::isfinite(rNev7.maxW);
        std::cout << "| rejected field | status=" << (rc7.status ? rc7.status : "?")
                  << " mPos=" << rc7.mPos << " mCert=" << rc7.mCert
                  << " rhoLow=" << std::scientific << std::setprecision(4) << rc7.rhoLow
                  << " rhoHigh=" << rc7.rhoHigh << std::fixed
                  << " activate=" << (act7 ? "true" : "false") << " (expect false) |\n";
        std::cout << "| converged adjoint | jacobiSteps=" << N_CONV
                  << " (positivity min mPos=" << rc7.mPos << ")"
                  << " vfSrc=" << vfSrc7 << " vfMin=" << vfMin7
                  << " positive=" << (pos7 ? "yes" : "NO") << " |\n";
        std::cout << "| analog never MC conv-F | histories=" << rN7
                  << " mean=" << rNev7.mean << " sd=" << rNev7.sd
                  << " cost=" << rNev7.cost << " vc=" << std::scientific << rNev7.vc << std::fixed
                  << " maxW=" << rNev7.maxW << " finite=" << (fin7 ? "yes" : "NO")
                  << " window always=SKIPPED (fail-closed activate=false) |\n";
        std::cout.flush();
    }

    // ---- Exp199: W=Tref strict first-moment adjoint window probe (Exp154c), accepted field only ----
    // WIN runHistory separates importance I/F (interior q=imp/sumI from F; w*=(1/6)/q) from the window
    // RR/split prediction reference W (pred=w*W[next]/wRef, wRef=W[src]); baseline window passes F=W=f.
    // Exp199 holds importance F=f unchanged and sets the prediction/reference W to a well-converged
    // independent first-moment adjoint fConv (400 power/Jacobi steps on the accepted aScale=1.0 field),
    // the W=Tref strict-reference hypothesis. Additive read-only runMc on the SAFE accepted/activated
    // window path (f>0, fConv>0, wRef>0, alpha=0.1/beta=4.0 exactly as baseline always); no activation/
    // runMc/certify/control-flow/stepResolve change. Rejected-field window stays fail-closed (the
    // structural/fail-closed probes above); this is the production-intended activated path, not that one.
    {
        std::cout << "\n| === Exp199 W=Tref strict-adjoint window probe on accepted aScale=1.0 field (F=f importance unchanged; W=fConv converged first-moment reference; window is the activated safe path) === |\n";
        const int N_TREF = 400;
        std::vector<double> fConv(m.size(), 0.0), rConv(m.size(), 0.0);
        for (int k = 0; k < N_TREF; ++k) jacobiStep(m, fConv, rConv);  // independent first-moment adjoint power/Jacobi (Pf+b), deterministic, accepted field
        const long long srcT = nodeIndex(m, sx, sy, sz);
        double fConvMin = std::numeric_limits<double>::infinity();
        for (double v : fConv) fConvMin = std::min(fConvMin, v);
        const double fSrc = f[srcT], fConvSrc = fConv[srcT];
        const bool trefPos = (fSrc > 0.0) && (fConvSrc > 0.0) && (fConvMin > 0.0);
        McOut tref = runMc(m, f, fConv, S, H, baseSeed, alpha, beta, sx, sy, sz);  // F=f importance/q unchanged; W=fConv strict Tref RR/split pred
        const bool trefFin = std::isfinite(tref.mean) && std::isfinite(tref.sd) &&
                             std::isfinite(tref.cost) && std::isfinite(tref.vc) &&
                             std::isfinite(tref.maxW) && std::isfinite(fConvSrc);
        std::cout << "| adjoint reference | jacobiSteps=" << N_TREF
                  << " fCertSrc=" << fSrc << " fConvSrc=" << fConvSrc
                  << " fConvMin=" << fConvMin << " positive=" << (trefPos ? "yes" : "NO") << " |\n";
        std::cout << "| baseline window F=W=f | mean=" << always.mean << " sd=" << always.sd
                  << " cost=" << always.cost << " vc=" << std::scientific << always.vc << std::fixed
                  << " maxW=" << always.maxW << " gainVsNever=" << (never.vc / always.vc) << " |\n";
        std::cout << "| W=Tref window F=f,W=fConv | mean=" << tref.mean << " sd=" << tref.sd
                  << " cost=" << tref.cost << " vc=" << std::scientific << tref.vc << std::fixed
                  << " maxW=" << tref.maxW << " gainVsNever=" << (never.vc / tref.vc)
                  << " finite=" << (trefFin ? "yes" : "NO")
                  << " (importance q/transport identical to baseline; only RR/split pred reference W f->fConv) |\n";
        std::cout.flush();
    }

    // ---- Exp199: W=Tref vs baseline-window paired parent-seed CI (Exp154c F/W decoupling) ----
    // The single-run W=Tref probe above was one seed/base and its ~2.7% vc/gain shift sat near window
    // parent-seed MC noise (Exp184/185/191/192). Exp199 closes that with the Exp173/184/185 parent-seed
    // deterministic-rerun pattern, paired common random numbers: for each of 5 parent seeds run BOTH
    // window policies S=1,H=200k with the SAME seed (baseline F=W=f; W=Tref F=f,W=fC99 converged adjoint),
    // then across-parent mean/SD and paired T-B difference. runMc/jacobiStep/certScan/activation unchanged;
    // accepted aScale=1.0 activated window path only (f>0, fC99>0, wRef>0, alpha=0.1/beta=4.0); no
    // rejected-field window. Pooled runMc S=5 seedBase+101(si+1); S=1 parent p uses seedBase'=baseSeed+101*p
    // so its internal +101 reproduces baseSeed+101(p+1). Additive observation; not a formal multi-base CI.
    {
        std::cout << "\n| === Exp199 W=Tref paired parent-seed CI (accepted aScale=1.0; 5 parents x S=1 H=200k; CRN; F=f fixed, W=f vs W=fConv) === |\n";
        const auto startRef = clk::now();
        const int N99 = 400;
        std::vector<double> fC99(m.size(), 0.0), rC99(m.size(), 0.0);
        for (int k = 0; k < N99; ++k) jacobiStep(m, fC99, rC99);  // converged first-moment adjoint, reused across all parents/policies
        auto ms = [](auto start){return std::chrono::duration<double,std::milli>(clk::now()-start).count();};
        const double extra = ms(startRef);
        const int NP = 5;
        double delta[NP], totalB[NP], totalT[NP];
        std::cout << std::setprecision(10) << "setup_ms=" << setupMs << " extra_ms=" << extra
                  << " source=" << fC99[nodeIndex(m,sx,sy,sz)] << '\n';
        const long long H1 = H;  // 200000
        double sbVc[5], tVc[5], sbCost[5], tCost[5], sbMax[5], tMax[5], dVc[5];
        for (int p = 0; p < NP; ++p) {
            const std::uint64_t sb99 = baseSeed + 101ULL * static_cast<unsigned long long>(p);
            McOut B99, T99;
            for(int j=0;j<2;++j){
                const bool ref=(p+j)%2;
                const auto start=clk::now();
                auto& out=ref?T99:B99;
                out=runMc(m,f,ref?fC99:f,1,H1,sb99,alpha,beta,sx,sy,sz);
                const double elapsed=ms(start);
                const double needed=std::ceil(out.sd*out.sd/1e-12);
                const double total=setupMs+(ref?extra:0)+needed*elapsed/H1;
                (ref?totalT:totalB)[p]=total;
                std::cout << std::setprecision(10) << "p=" << p << " ref=" << ref
                          << " mean=" << out.mean << " sd=" << out.sd << " ms=" << elapsed
                          << " Hneeded=" << needed << " total_ms=" << total << '\n';
            }
            delta[p]=totalT[p]-totalB[p];
            sbVc[p]=B99.vc; tVc[p]=T99.vc; sbCost[p]=B99.cost; tCost[p]=T99.cost;
            sbMax[p]=B99.maxW; tMax[p]=T99.maxW; dVc[p]=T99.vc-B99.vc;
            std::cout << "| p" << p << " seed=" << (sb99+101ULL)
                      << " vcB=" << std::scientific << std::setprecision(4) << B99.vc
                      << " vcT=" << T99.vc << std::fixed
                      << " costB=" << B99.cost << " costT=" << T99.cost
                      << " maxB=" << B99.maxW << " maxT=" << T99.maxW
                      << " dVc=" << std::scientific << dVc[p] << std::fixed << " |\n";
            std::cout.flush();
        }
        auto mean99 = [&](const double* a){ double s=0; for(int i=0;i<NP;++i) s+=a[i]; return s/NP; };
        auto sd99 = [&](const double* a, double mu){ double s=0; for(int i=0;i<NP;++i){ double d=a[i]-mu; s+=d*d; } return std::sqrt(s/(NP-1)); };
        const double mB=mean99(sbVc), mT=mean99(tVc), mCB=mean99(sbCost), mCT=mean99(tCost);
        const double mxB=mean99(sbMax), mxT=mean99(tMax), mD=mean99(dVc);
        const double sdB=sd99(sbVc,mB), sdT=sd99(tVc,mT), sdD=sd99(dVc,mD);
        const double seD = sdD/std::sqrt(static_cast<double>(NP));
        const double dt=mean99(delta);
        std::cout << std::setprecision(9) << "total_ms B=" << mean99(totalB) << " T=" << mean99(totalT)
                  << " diff=" << dt << " half95=" << 2.776445*sd99(delta,dt)/std::sqrt(double(NP))
                  << " dVc_half95=" << std::scientific << 2.776445*seD << '\n';
        const double zD = (seD>0.0) ? mD/seD : 0.0;
        const bool fin99 = std::isfinite(mB)&&std::isfinite(mT)&&std::isfinite(mCB)&&std::isfinite(mCT)&&
                           std::isfinite(mxB)&&std::isfinite(mxT)&&std::isfinite(mD)&&std::isfinite(zD)&&(fC99[nodeIndex(m,sx,sy,sz)]>0.0);
        std::cout << "| parent mean (n=5) | vcB=" << std::scientific << mB << "+-" << sdB
                  << " vcT=" << mT << "+-" << sdT << std::fixed
                  << " costB=" << mCB << " costT=" << mCT
                  << " maxB=" << mxB << " maxT=" << mxT << " |\n";
        std::cout << "| paired T-B | mean dVc=" << std::scientific << mD << " sdD=" << sdD
                  << " SE=" << seD << " z=" << zD << std::fixed
                  << " gainB=" << (never.vc/mB) << " gainT=" << (never.vc/mT)
                  << " finite=" << (fin99 ? "yes" : "NO")
                  << " (descriptive n=5 single-base parent CI; |z|<=3 = not significant; not formal multi-base) |\n";
        std::cout.flush();
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- maxW/T_ref uses the analog sample mean as the T_ref estimate.\n";
    std::cout << "- var*cost = sample variance x mean particle steps per history.\n";
    std::cout << "- regret = policy var*cost / min(never, always); gain vs never = never/always.\n";
    std::cout << "- the window is mean-preserving, so activation cannot bias the estimator.\n";
    return 0;
}
#endif
