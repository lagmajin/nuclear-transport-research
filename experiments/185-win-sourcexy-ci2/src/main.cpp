// Exp185: per-parent seed CI for x=4 (Exp182) / y=4 (Exp183) source controls at H=200k.
// Exp173/174 deterministic S=1 parent-rerun methodology (seedBase+101*(si+1)); runMc unmodified.
// Pooled baseline inherited from the Exp183 y=4 chrono harness; the CI block loops both positions.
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
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I, const std::vector<double>& W,
                          double wRef, double alpha, double beta, int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, sz, 1.0});
    WalkOut out;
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

int main() {
    const int g = 16;
    const int S = 5;
    const long long H = 200000;
    const std::uint64_t baseSeed = 20261224ULL;  // Exp185: independent second seedBase (Exp174 precedent); Exp185 first base was 20261223.
    // Exp183: y-offset source control (Exp161 H=10k control), H=200k modern harness.
    const int sx = g / 2, sy = 4, sz = g / 2;  // source y 8 -> 4 (8,4,8); y<=hi(=4) high-absorption layer aa=0.20 (Exp161 topology)
    const double alpha = 0.1, beta = 4.0;
    const double rhoTol = 0.95;

    std::cout << "Exp185: parent-seed CI for x=4 / y=4 source controls at H=200k (Issue #4, Exp154c/173/174). Pooled baseline y=4 (Exp183); per-position S=1 parent reruns follow.\n";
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

    // ---- Exp185: per-parent seed CI for x=4 and y=4 source controls (Issue #4, Exp154c/173/174) ----
    // runMc unmodified; Exp173 deterministic S=1 parent rerun generalized to the two H=200k
    // source positions from Exp182 (x=4) / Exp183 (y=4). z stays center. Per-position
    // sx/sy/sz shadow the outer pooled-baseline coords within each loop body (legal nested scope).
    {
        struct Pos { int px, py, pz; const char* tag; };
        const Pos positions[2] = {
            { 4,     g / 2, g / 2, "x=4 (Exp182)" },
            { g / 2, 4,     g / 2, "y=4 (Exp183)" }
        };
        for (int pi = 0; pi < 2; ++pi) {
            const int sx = positions[pi].px;
            const int sy = positions[pi].py;
            const int sz = positions[pi].pz;
            const char* posTag = positions[pi].tag;

            std::vector<McOut> pN, pA;
            pN.reserve(S); pA.reserve(S);
            using pclk = std::chrono::steady_clock;
            auto tp0 = pclk::now();
            for (int si = 0; si < S; ++si) {
                std::uint64_t ps = baseSeed + 101ULL * (static_cast<std::uint64_t>(si) + 1ULL);
                pN.push_back(runMc(m, f, f, 1, H, ps, 0.0, 0.0, sx, sy, sz));
            }
            auto tp1 = pclk::now();
            for (int si = 0; si < S; ++si) {
                std::uint64_t ps = baseSeed + 101ULL * (static_cast<std::uint64_t>(si) + 1ULL);
                pA.push_back(runMc(m, f, f, 1, H, ps, alpha, beta, sx, sy, sz));
            }
            auto tp2 = pclk::now();
            double pMcN = std::chrono::duration<double, std::milli>(tp1 - tp0).count();
            double pMcA = std::chrono::duration<double, std::milli>(tp2 - tp1).count();

            std::cout << "\n| === Exp185 parent-seed CI: " << posTag
                      << " (S=1 x H=" << H << " each; seedBase+101*(si+1); deterministic parent rerun) === |\n";
            std::cout << "| si | policy | mean | maxW/analogMean | cost | vc |\n";
            std::cout << "|---|---|---|---|---|---|\n";
            for (int si = 0; si < S; ++si) {
                double refN = pN[si].mean > 0.0 ? pN[si].mean : 1.0;
                std::cout << "| " << si << " | never | " << std::setprecision(4) << pN[si].mean
                          << " | " << std::scientific << std::setprecision(3) << pN[si].maxW / refN
                          << std::fixed << " | " << std::setprecision(1) << pN[si].cost
                          << " | " << std::scientific << pN[si].vc << std::fixed << " |\n";
                std::cout << "| " << si << " | window | " << std::setprecision(4) << pA[si].mean
                          << " | " << std::scientific << std::setprecision(3) << pA[si].maxW / refN
                          << std::fixed << " | " << std::setprecision(1) << pA[si].cost
                          << " | " << std::scientific << pA[si].vc << std::fixed << " |\n";
            }

            double mnM = 0.0, mnV = 0.0, mnW = 0.0;
            for (int si = 0; si < S; ++si) { mnM += pA[si].mean; mnV += pA[si].vc; mnW += pA[si].maxW; }
            mnM /= S; mnV /= S; mnW /= S;
            double sdM = 0.0, sdV = 0.0;
            for (int si = 0; si < S; ++si) {
                double dM = pA[si].mean - mnM; sdM += dM * dM;
                double dV = pA[si].vc - mnV; sdV += dV * dV;
            }
            sdM = std::sqrt(sdM / (S - 1)); sdV = std::sqrt(sdV / (S - 1));
            int nonPos = 0;
            for (int si = 0; si < S; ++si) { if (!(pA[si].mean > 0.0)) ++nonPos; }

            double nMn = 0.0, nVn = 0.0;
            for (int si = 0; si < S; ++si) { nMn += pN[si].mean; nVn += pN[si].vc; }
            nMn /= S; nVn /= S;
            double nSd = 0.0, nSdV = 0.0;
            for (int si = 0; si < S; ++si) {
                double d = pN[si].mean - nMn; nSd += d * d;
                double dv = pN[si].vc - nVn; nSdV += dv * dv;
            }
            nSd = std::sqrt(nSd / (S - 1)); nSdV = std::sqrt(nSdV / (S - 1));
            double winGain = (mnV > 0.0) ? (nVn / mnV) : 0.0;

            std::cout << "| " << posTag << " window summary | mean=" << std::setprecision(5) << mnM
                      << " SD=" << sdM << " meanCV=" << (mnM > 0 ? sdM / mnM : 0.0)
                      << " | vc mean=" << std::scientific << mnV << " SD=" << sdV
                      << " vcCV=" << (mnV > 0 ? sdV / mnV : 0.0) << std::fixed
                      << " | maxW mean=" << mnW << " | nonPos=" << nonPos
                      << " | MC ms an=" << pMcN << " win=" << pMcA << " |\n";
            std::cout << "| " << posTag << " never summary  | mean=" << std::setprecision(5) << nMn
                      << " SD=" << nSd << " meanCV=" << (nMn > 0 ? nSd / nMn : 0.0)
                      << " | vc mean=" << std::scientific << nVn << " SD=" << nSdV
                      << " vcCV=" << (nVn > 0 ? nSdV / nVn : 0.0) << std::fixed
                      << " | gain(neverVc/winVc)=" << winGain << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- maxW/T_ref uses the analog sample mean as the T_ref estimate.\n";
    std::cout << "- var*cost = sample variance x mean particle steps per history.\n";
    std::cout << "- regret = policy var*cost / min(never, always); gain vs never = never/always.\n";
    std::cout << "- the window is mean-preserving, so activation cannot bias the estimator.\n";
    return 0;
}
