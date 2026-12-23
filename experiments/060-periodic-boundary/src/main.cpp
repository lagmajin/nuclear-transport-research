// Exp060: certified rule with a periodic left face.
// 2D 32x32: the -x move from x=1 wraps to x=gx instead of being absorbed;
// the +x move from x=gx is still the scoring exit. Compared with the
// absorbing-left baseline (m_cert=79, Exp053).
// Reports m_cert, the certified interval, m(1e-6), rho at that field, and MC
// validation (S=5 x H=10k) against the theoretical variance.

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
    bool periodicX = false;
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
            else if (m.periodicX) sum += f[y0 * gx + (gx - 1)];  // wrap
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

static double supportMinQ(const ModelG& m, const std::vector<double>& I) {
    double minQ = 1e300;
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[4];
            bool req[4];
            if (x == 1 && !m.periodicX) { imp[0] = 0.0; req[0] = false; }
            else { imp[0] = std::max(I[IDXg(x == 1 ? m.gx : x - 1, y, m.gx)], 0.0); req[0] = true; }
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
            imp[0] = (x == 1 && !m.periodicX) ? 0.0
                     : std::max(F[IDXg(x == 1 ? gx : x - 1, y, gx)], 0.0);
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
                if (d == 0) {
                    int nx = (x == 1) ? (m.periodicX ? gx : 0) : x - 1;
                    if (nx > 0) rows[i].push_back({IDXg(nx, y, gx), coeff});
                } else if (d == 1) {
                    if (x == gx) rhs[i] += coeff;
                    else rows[i].push_back({IDXg(x + 1, y, gx), coeff});
                } else if (d == 2) {
                    if (y > 1) rows[i].push_back({IDXg(x, y - 1, gx), coeff});
                } else {
                    if (y < gy) rows[i].push_back({IDXg(x, y + 1, gx), coeff});
                }
            }
        }
}

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int iters = 0;
    bool decided = false;
    bool accept = false;
};

static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, double decideAt,
                           int itMax = 40000) {
    RhoResult out;
    if (static_cast<int>(x.size()) != N) x.assign(N, 1.0L);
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
        out.rho = out.rhoHigh;
        if (decideAt > 0.0) {
            if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
            if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
        } else if (any && (hi - lo) <= 1e-9L * hi) {
            break;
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
    long long iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int acceptProbe = 0;
};

// 2D policy: delay 1.25x, spacing 1.25, probe 40 gated at prev upper bound < 1.20.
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
            std::vector<double> rhs;
            buildM2(m, f, rows, rhs);
            RhoResult used;
            int probeUsed = 0;
            if (prevHi < 1.20) {
                std::vector<long double> xp(f.begin(), f.end());
                RhoResult cp = rhoOfRows(rows, N, xp, rhoTol, 40);
                probeUsed = cp.iters;
                out.iters += cp.iters;
                if (cp.decided) used = cp;
                else {
                    RhoResult cw = rhoOfRows(rows, N, xd, rhoTol);
                    out.iters += cw.iters;
                    used = cw;
                }
            } else {
                RhoResult cw = rhoOfRows(rows, N, xd, rhoTol);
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
        if (x == 1 && !m.periodicX) imp[0] = 0.0;
        else imp[0] = I[IDXg(x == 1 ? m.gx : x - 1, y, m.gx)];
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
        if (dir == 0) nx = (x == 1) ? (m.periodicX ? m.gx : 0) : x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (ny == 0 || ny == m.gy + 1) return {0.0, w};
        if (nx == 0) return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny;
    }
}

int main() {
    const int g = 32;
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int sx = g / 2, sy = g / 2;

    std::cout << "Exp060: certified rule with a periodic left face (2D 32x32)\n";
    std::cout << "periodic: -x from x=1 wraps to x=gx; +x from x=gx still scores. S=" << S
              << " x H=" << H << " MC per validated field\n";
    std::cout << std::setprecision(6) << std::fixed;

    for (bool per : {false, true}) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = 20; m.b = 0.15; m.periodicX = per;
        const int N = g * g;

        std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
        auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = IDXg(x, y, g);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                if (x > 1) atT(i, IDXg(x - 1, y, g)) -= si / 4.0;
                else if (per) atT(i, IDXg(g, y, g)) -= si / 4.0;
                if (x == g) bvec[i] += si / 4.0;
                else atT(i, IDXg(x + 1, y, g)) -= si / 4.0;
                if (y > 1) atT(i, IDXg(x, y - 1, g)) -= si / 4.0;
                if (y < g) atT(i, IDXg(x, y + 1, g)) -= si / 4.0;
            }
        std::vector<double> T = solveLinear(N, AT, bvec);
        const double tRef = T[IDXg(sx, sy, g)];

        CertScan cs = certScan(m);

        int m6 = -1;
        {
            std::vector<double> f(N, 0.0), R(N, 0.0);
            for (int k = 1; k <= 64 * g + 256; ++k) {
                jacobiStep(m, f, R);
                double me = 0.0;
                for (int i = 0; i < N; ++i) me = std::max(me, std::fabs(f[i] - T[i]));
                if (me < 1e-6) { m6 = k; break; }
            }
        }

        std::cout << "\n--- " << (per ? "periodic left face" : "absorbing left face")
                  << " (T_ref=" << std::scientific << std::setprecision(5) << tRef
                  << std::fixed << ") ---\n";
        std::cout << "  m_pos=" << cs.mPos << ", m_cert=" << cs.mCert << " (certified ["
                  << std::scientific << std::setprecision(4) << cs.rhoLow << ","
                  << cs.rhoHigh << "], probe " << cs.acceptProbe << ", cert iters "
                  << cs.iters << "), m(1e-6)=" << m6 << std::fixed << "\n";
        std::cout << "| field | minQ | rho | var_th | sd_MC/sd_th | z | maxW/T_ref |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        for (int mm : {m6, cs.mCert}) {
            if (mm <= 0) continue;
            std::vector<double> F(N, 0.0), R(N, 0.0);
            for (int k = 0; k < mm; ++k) jacobiStep(m, F, R);
            double minQ = supportMinQ(m, F);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F, rows, rhs);
            std::vector<long double> x1(N, 1.0L);
            RhoResult rr = rhoOfRows(rows, N, x1, -1.0);
            double varTh = std::numeric_limits<double>::infinity();
            if (rr.rhoLow < 1.0) {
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
            std::cout << "| " << mm << (mm == cs.mCert ? " (cert)" : " (1e-6)") << " | "
                      << std::scientific << std::setprecision(2) << minQ << " | "
                      << std::setprecision(4) << rr.rho << " | ";
            if (std::isfinite(varTh)) std::cout << varTh;
            else std::cout << "inf";
            std::cout << " | " << (zerovar ? 0.0 : ratio) << " | " << std::setprecision(3)
                      << z << " | " << maxW / tRef << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- periodic wraps only the -x move from x=1 to x=gx; the +x move from x=gx still\n";
    std::cout << "  scores, so the detector plane is embedded in the periodic x direction.\n";
    std::cout << "- y faces stay absorbing (score 0), as in Exp041-059.\n";
    std::cout << "- MC |z|<=3 at rho>=1 is a false positive (Exp046/047).\n";
    return 0;
}
