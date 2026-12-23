// Exp047: decision-mode rho certificate inside the zero-start Jacobi scan loop.
// Compares the certified stopping rule (accept when Collatz rhoHigh <= 0.95)
// against fixed error thresholds m(1e-4)/m(1e-6) at 32x32 and 64x64:
// stopping iteration, total cost in Jacobi-step equivalents, and MC safety.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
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
static std::vector<double> fieldAt(const ModelG& m, int steps) {
    std::vector<double> f(m.gx * m.gy, 0.0), R(m.gx * m.gy, 0.0);
    for (int k = 0; k < steps; ++k) jacobiStep(m, f, R);
    return f;
}

static double supportMinQ(const ModelG& m, const std::vector<double>& I) {
    double minQ = 1e300;
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[4];
            bool req[4];
            if (x == 1) { imp[0] = 0.0; req[0] = false; }
            else { imp[0] = std::max(I[IDXg(x - 1, y, m.gx)], 0.0); req[0] = true; }
            if (x == m.gx) { imp[1] = 1.0; req[1] = true; }
            else { imp[1] = std::max(I[IDXg(x + 1, y, m.gx)], 0.0); req[1] = true; }
            if (y == 1) { imp[2] = 0.0; req[2] = false; }
            else { imp[2] = std::max(I[IDXg(x, y - 1, m.gx)], 0.0); req[2] = true; }
            if (y == m.gy) { imp[3] = 0.0; req[3] = false; }
            else { imp[3] = std::max(I[IDXg(x, y + 1, m.gx)], 0.0); req[3] = true; }
            double sumPos = 0.0;
            for (int d = 0; d < 4; ++d) sumPos += imp[d];
            for (int d = 0; d < 4; ++d) {
                if (!req[d]) continue;
                double q = (sumPos > 0.0) ? imp[d] / sumPos : 0.25;
                minQ = std::min(minQ, q);
            }
        }
    return minQ;
}

static void buildM2(const ModelG& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    int gx = m.gx, gy = m.gy, N = gx * gy;
    rows.assign(N, {});
    rhs.assign(N, 0.0);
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
                else if (d == 1) { if (x == gx) rhs[i] += coeff; else rows[i].push_back({IDXg(x + 1, y, gx), coeff}); }
                else if (d == 2) { if (y > 1) rows[i].push_back({IDXg(x, y - 1, gx), coeff}); }
                else { if (y < gy) rows[i].push_back({IDXg(x, y + 1, gx), coeff}); }
            }
        }
}

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int iters = 0;
    double residual = 0.0;
    bool decided = false;
    bool accept = false;
};

// Damped power iteration on M2 (long double), certified by Collatz-Wielandt
// bounds. decideAt > 0 stops as soon as the bounds decide rho vs decideAt.
static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, int itMax = 20000,
                           double decideAt = -1.0) {
    if (static_cast<int>(x.size()) != N) x.assign(N, 1.0L);
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
    RhoResult out;
    bool restarted = false;
    int lastGapIt = 0;
    long double lastGap = 1e300L;
    for (int it = 0; it < itMax; ++it) {
        for (int i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
            y[i] = sum;
        }
        long double mx = 0.0L;
        for (int i = 0; i < N; ++i) mx = std::max(mx, std::fabs(y[i]));
        if (!(mx > 0.0L)) { out.rho = 0.0; return out; }
        long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
        bool any = false;
        for (int i = 0; i < N; ++i) {
            if (!(x[i] > 0.0L)) continue;
            long double r = y[i] / x[i];
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            any = true;
        }
        out.rho = static_cast<double>(mx);
        out.iters = it + 1;
        long double gap = any ? (hi - lo) / hi : 0.0L;
        if (decideAt > 0.0 && any) {
            if (static_cast<double>(hi) <= decideAt) {
                out.decided = true; out.accept = true;
                out.rhoLow = static_cast<double>(lo); out.rhoHigh = static_cast<double>(hi);
                break;
            }
            if (static_cast<double>(lo) >= decideAt) {
                out.decided = true; out.accept = false;
                out.rhoLow = static_cast<double>(lo); out.rhoHigh = static_cast<double>(hi);
                break;
            }
        } else if (any && gap <= 1e-9L) {
            out.rhoLow = static_cast<double>(lo);
            out.rhoHigh = static_cast<double>(hi);
            break;
        }
        if (!restarted && it - lastGapIt > 400 && gap > 0.9L * lastGap) {
            for (long double& v : x) v = 1.0L;
            restarted = true; lastGap = 1e300L; lastGapIt = it;
        } else if (gap < 0.9L * lastGap) { lastGap = gap; lastGapIt = it; }
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) { out.rho = 0.0; return out; }
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    if (out.rhoLow == 0.0 && out.rhoHigh == 0.0) {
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
        out.rhoLow = any ? static_cast<double>(lo) : 0.0;
        out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
    }
    return out;
}

struct Sample { double score; double w; };
static Sample dirClampSample(std::mt19937_64& rng, const ModelG& m, int x0, int y0,
                             const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
        double imp[4];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDXg(x - 1, y, m.gx)];
        if (x == m.gx) imp[1] = 1.0; else imp[1] = I[IDXg(x + 1, y, m.gx)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDXg(x, y - 1, m.gx)];
        if (y == m.gy) imp[3] = 0.0; else imp[3] = I[IDXg(x, y + 1, m.gx)];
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
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0 || ny == 0 || ny == m.gy + 1) return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny;
    }
}

struct McResult {
    double mean = 0.0, sd = 0.0, z = 0.0, maxW = 0.0, ratio = 0.0;
    bool zerovar = false;
};

int main() {
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double rhoTol = 0.95;

    std::cout << "Exp047: decision-mode rho certificate in the zero-start Jacobi scan loop\n";
    std::cout << "32x32 and 64x64 nonseparable barrier (x=0.625g, b=0.15), S=" << S
              << " x H=" << H << " MC per validated field\n";
    std::cout << "rule: from m_pos, check at geometric checkpoints (x1.25) and accept the first m\n";
    std::cout << "with certified rhoHigh<=0.95; compare with m(1e-4)/m(1e-6) on max|f-T|\n";
    std::cout << std::setprecision(6) << std::fixed;

    for (int g : {32, 64}) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = static_cast<int>(std::lround(0.625 * g)); m.b = 0.15;
        const int sx = g / 2, sy = g / 2;
        const int N = g * g;

        // reference T (relative residual 1e-13) - cost recorded: a fixed error
        // threshold needs T to evaluate max|f-T|.
        std::vector<double> f(N, 0.0), R(N, 0.0), T(N, 0.0);
        int itersT = 0;
        for (; itersT < 200000; ++itersT) {
            residualBuf(m, f, R);
            double mrRel = 0.0;
            for (int i = 0; i < N; ++i)
                mrRel = std::max(mrRel, std::fabs(R[i]) / std::max(f[i], 1e-300));
            if (mrRel <= 1e-13) break;
            for (int i = 0; i < N; ++i) f[i] -= R[i];
        }
        T = f;
        const double tRef = T[IDXg(sx, sy, g)];

        // timing of one Jacobi step and one power-iteration sweep
        std::vector<double> ft(N, 0.0), Rt(N, 0.0);
        auto t0 = std::chrono::steady_clock::now();
        for (int k = 0; k < 200; ++k) jacobiStep(m, ft, Rt);
        auto t1 = std::chrono::steady_clock::now();
        const double jacUs = std::chrono::duration<double, std::micro>(t1 - t0).count() / 200.0;

        // scan loop with decision certificate
        f.assign(N, 0.0);
        std::vector<long double> xd(N, 1.0L);
        int mPos = -1, mErr4 = -1, mErr6 = -1, mCert = -1;
        int nextCheck = -1;
        bool certDone = false;
        double rhoHighCert = 0.0, rhoLowCert = 0.0;
        long long certIters = 0;
        int certCalls = 0;
        double certUs = 0.0;
        std::vector<std::array<double, 3>> certLog;  // m, iterations, accepted
        const int cap = 64 * g + 256;
        for (int k = 1; k <= cap; ++k) {
            jacobiStep(m, f, R);
            if (mPos < 0) {
                bool allPos = true;
                for (double v : f)
                    if (!(v > 0.0)) { allPos = false; break; }
                if (allPos) { mPos = k; nextCheck = k; }
            }
            if (mErr4 < 0 || mErr6 < 0) {
                double me = 0.0;
                for (int i = 0; i < N; ++i) me = std::max(me, std::fabs(f[i] - T[i]));
                if (mErr4 < 0 && me < 1e-4) mErr4 = k;
                if (mErr6 < 0 && me < 1e-6) mErr6 = k;
            }
            if (mPos >= 0 && !certDone && k == nextCheck) {
                std::vector<std::vector<std::pair<int, double>>> rows;
                std::vector<double> rhs;
                buildM2(m, f, rows, rhs);
                auto tc0 = std::chrono::steady_clock::now();
                RhoResult rd = rhoOfRows(rows, N, xd, 20000, rhoTol);
                auto tc1 = std::chrono::steady_clock::now();
                certUs += std::chrono::duration<double, std::micro>(tc1 - tc0).count();
                certIters += rd.iters;
                ++certCalls;
                certLog.push_back({static_cast<double>(k), static_cast<double>(rd.iters),
                                   (rd.decided && rd.accept) ? 1.0 : 0.0});
                if (rd.decided && rd.accept) {
                    mCert = k;
                    rhoHighCert = rd.rhoHigh;
                    rhoLowCert = rd.rhoLow;
                    certDone = true;
                } else {
                    nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
                }
            }
            if (certDone && mErr4 >= 0 && mErr6 >= 0) break;
        }

        std::cout << "\n=== " << g << "x" << g << " (T_ref=" << std::scientific
                  << std::setprecision(5) << tRef << std::fixed << ") ===\n";
        std::cout << "Jacobi step=" << std::setprecision(2) << jacUs << " us; T solve=" << itersT
                  << " steps (needed to know the error thresholds)\n";
        std::cout << "m_pos=" << mPos << ", m(1e-4)=" << mErr4 << ", m(1e-6)=" << mErr6
                  << ", m_cert(rho<=" << rhoTol << ")=" << mCert
                  << " (certified rho in [" << std::scientific << std::setprecision(4)
                  << rhoLowCert << "," << rhoHighCert << "]" << std::fixed << ")\n";
        std::cout << "certificate calls=" << certCalls << ", power iterations=" << certIters
                  << " (" << std::setprecision(1) << (certUs / 1000.0) << " ms)\n";
        std::cout << "certificate log (m, iterations, accept):";
        for (const auto& c : certLog)
            std::cout << " (" << static_cast<int>(c[0]) << "," << static_cast<int>(c[1])
                      << "," << (c[2] > 0.5 ? "yes" : "no") << ")";
        std::cout << "\n";
        std::cout << "cost (wall): field " << mCert << " steps = "
                  << (mCert * jacUs / 1000.0) << " ms + certificate = "
                  << (certUs / 1000.0) << " ms -> total " << (mCert * jacUs + certUs) / 1000.0
                  << " ms\n";
        std::cout << "fixed-threshold rule: field " << mErr6 << " steps = "
                  << (mErr6 * jacUs / 1000.0) << " ms + T solve " << itersT << " steps = "
                  << (itersT * jacUs / 1000.0) << " ms -> total "
                  << ((mErr6 + itersT) * jacUs / 1000.0) << " ms\n";
        std::cout << "m_cert/m(1e-6)=" << std::setprecision(2)
                  << static_cast<double>(mCert) / mErr6 << "\n";

        // MC + theory validation of the two stopped fields
        std::cout << "| rule | m | minQ | rho | var_th | sd_MC/sd_th | z | maxW/T_ref |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        for (int mm : {mErr6, mCert}) {
            if (mm <= 0) continue;
            std::vector<double> F = fieldAt(m, mm);
            double minQ = supportMinQ(m, F);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F, rows, rhs);
            std::vector<long double> x(N, 1.0L);
            RhoResult rr = rhoOfRows(rows, N, x);
            double varTh = std::numeric_limits<double>::infinity();
            if (rr.rho < 1.0) {
                std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
                for (int i = 0; i < N; ++i) {
                    A2[static_cast<size_t>(i) * N + i] = 1.0;
                    for (const auto& pr : rows[i])
                        A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
                }
                std::vector<double> u = solveLinear(N, A2, rhs);
                varTh = std::max(0.0, u[IDXg(sx, sy, g)] - tRef * tRef);
            }
            long double mean = 0.0L, M2acc = 0.0L;
            long long n = 0;
            double maxW = 0.0;
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                long long coll = 0;
                for (long long h = 0; h < H; ++h) {
                    Sample sp = dirClampSample(rng, m, sx, sy, F, coll);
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
            std::cout << "| " << ((mm == mCert) ? "cert" : "1e-6") << " | " << mm << " | "
                      << std::scientific << std::setprecision(2) << minQ << " | "
                      << std::setprecision(4) << rr.rho << " | ";
            if (std::isfinite(varTh)) std::cout << varTh;
            else std::cout << "inf";
            std::cout << " | " << (zerovar ? 0.0 : ratio) << " | " << std::setprecision(3)
                      << z << " | " << maxW / tRef << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- m_cert is the first checkpoint certified with rhoHigh<=0.95 (A: exact bound check).\n";
    std::cout << "- fixed thresholds m(1e-4)/m(1e-6) are defined by max|f-T| and require the\n";
    std::cout << "  converged T (cost listed above), which the rho certificate does not need.\n";
    std::cout << "- cost is reported in wall time; one certificate power iteration is much more\n";
    std::cout << "  expensive than one double-precision Jacobi step (long double + bounds), so\n";
    std::cout << "  the iteration counts are not directly comparable as work units.\n";
    return 0;
}
