// Exp044: scaling of the second-moment spectral-radius boundary m*
// (smallest admissible Jacobi iteration count with rho(M2) < 1)
// for zero-start Jacobi direction-bias fields, 2D vs 3D and grid size.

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

struct Model {
    int L = 32;
    int dim = 2;
    int dirs = 4;
    int bx = 20;
    double b = 0.15;
    double aScale = 1.0;
    int gz() const { return dim == 3 ? L : 1; }
    long long size() const {
        return dim == 2 ? static_cast<long long>(L) * L
                        : static_cast<long long>(L) * L * L;
    }
    // Same layered medium as Exp041-043: absorbing boundary layers in y,
    // absorbing barrier plane at x = bx.
    double a(int x, int y) const {
        int hi = L / 4;
        double aa = (y <= hi || y > L - hi) ? 0.20 : 0.10;
        aa *= aScale;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline bool inDomain(const Model& m, int x, int y, int z) {
    if (x < 1 || x > m.L || y < 1 || y > m.L) return false;
    if (m.dim == 3 && (z < 1 || z > m.L)) return false;
    return true;
}
static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    if (m.dim == 2) return static_cast<long long>(y - 1) * m.L + (x - 1);
    return (static_cast<long long>(z - 1) * m.L + (y - 1)) * m.L + (x - 1);
}

// R = (I - K) f - b  (zero-start Jacobi residual; score only on the right face).
static void residual(const Model& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    const int L = m.L, dirs = m.dirs;
    for (int z = 1; z <= m.gz(); ++z)
        for (int y = 1; y <= L; ++y)
            for (int x = 1; x <= L; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double sum = 0.0;
                for (int d = 0; d < dirs; ++d) {
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (inDomain(m, nx, ny, nz)) sum += f[nodeIndex(m, nx, ny, nz)];
                }
                const double si = m.s(x, y);
                const double bi = (x == L) ? si / dirs : 0.0;
                R[i] = (f[i] - (si / dirs) * sum) - bi;
            }
}

// One zero-start Jacobi step f <- K f + b.
static void jacobiStep(const Model& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

// Field after `steps` zero-start Jacobi iterations.
static std::vector<double> fieldAt(const Model& m, int steps) {
    std::vector<double> f(m.size(), 0.0), R(m.size(), 0.0);
    for (int k = 0; k < steps; ++k) jacobiStep(m, f, R);
    return f;
}

// Minimum positive transition probability over transitions that can carry
// score (same definition as Exp042/043 supportMinQ).
static double supportMinQ(const Model& m, const std::vector<double>& F) {
    double minQ = 1e300;
    const int L = m.L, dirs = m.dirs;
    for (int z = 1; z <= m.gz(); ++z)
        for (int y = 1; y <= L; ++y)
            for (int x = 1; x <= L; ++x) {
                double imp[6];
                bool req[6];
                for (int d = 0; d < dirs; ++d) {
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (!inDomain(m, nx, ny, nz)) {
                        imp[d] = (d == 1) ? 1.0 : 0.0;  // right face scores
                        req[d] = (d == 1);
                    } else {
                        imp[d] = std::max(F[nodeIndex(m, nx, ny, nz)], 0.0);
                        req[d] = true;
                    }
                }
                double sumPos = 0.0;
                for (int d = 0; d < dirs; ++d) sumPos += imp[d];
                for (int d = 0; d < dirs; ++d) {
                    if (!req[d]) continue;
                    const double q = (sumPos > 0.0) ? imp[d] / sumPos : 1.0 / dirs;
                    minQ = std::min(minQ, q);
                }
            }
    return minQ;
}

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0;   // Collatz-Wielandt lower bound  min_i (M2 x)_i / x_i
    double rhoHigh = 0.0;  // Collatz-Wielandt upper bound  max_i (M2 x)_i / x_i
    int iters = 0;
    double residual = 0.0;  // ||M2 x - rho x||_inf / rho
    long long zeros = 0;    // zero entries left in the Perron vector
    bool overflow = false;
};

// Spectral radius of M2 by damped power iteration.
// M2[i][j] = sum_{d->j} (s_i/dirs)^2 / q_d(i), q_d(i) from field F
// (exit right carries score, other out-of-domain faces carry 0).
// x is a warm-start / carry-over Perron vector.
static RhoResult rhoOfField(const Model& m, const std::vector<double>& F,
                            std::vector<long double>& x, int itMax = 4000,
                            bool clampQ = false) {
    const long long N = m.size();
    const int dirs = m.dirs;
    std::vector<std::array<int, 6>> tgt(N);
    std::vector<std::array<double, 6>> coef(N);
    for (int z = 1; z <= m.gz(); ++z)
        for (int y = 1; y <= m.L; ++y)
            for (int x = 1; x <= m.L; ++x) {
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
                    tgt[i][d] = -1;
                    coef[i][d] = 0.0;
                    if (imp[d] <= 0.0) continue;  // never selected by the sampler
                    double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    if (clampQ) q = std::min(std::max(q, 1e-12), 1.0 - 1e-12);
                    const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (!inDomain(m, nx, ny, nz)) continue;  // exit: rhs only
                    tgt[i][d] = static_cast<int>(nodeIndex(m, nx, ny, nz));
                    coef[i][d] = fac * fac / q;
                }
            }

    if (static_cast<long long>(x.size()) != N) x.assign(N, 1.0L);
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) {
        for (long double& v : x) v = 1.0L;
        xm = 1.0L;
    }
    for (long double& v : x) v = std::fabs(v) / xm;

    std::vector<long double> y(N, 0.0L);
    RhoResult out;
    bool restarted = false;
    int lastGapIt = 0;
    double lastGap = 1e300;
    for (int it = 0; it < itMax; ++it) {
        for (long long i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (int d = 0; d < dirs; ++d) {
                const int t = tgt[i][d];
                if (t >= 0) sum += static_cast<long double>(coef[i][d]) * x[t];
            }
            y[i] = sum;
        }
        long double mx = 0.0L;
        for (long long i = 0; i < N; ++i) mx = std::max(mx, std::fabs(y[i]));
        if (!(mx > 0.0L)) { out.rho = 0.0; out.iters = it; return out; }
        if (mx > 1e250L) { out.rho = static_cast<double>(mx); out.iters = it; out.overflow = true; return out; }
        // Collatz-Wielandt gap: a certified convergence measure.
        long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
        bool any = false;
        for (long long i = 0; i < N; ++i) {
            if (!(x[i] > 0.0L)) continue;
            const long double r = y[i] / x[i];
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            any = true;
        }
        out.rho = static_cast<double>(mx);
        out.iters = it + 1;
        const long double gap = any ? (hi - lo) / hi : 0.0L;
        if (any && gap <= 1e-9L) {
            out.rhoLow = static_cast<double>(lo);
            out.rhoHigh = static_cast<double>(hi);
            break;
        }
        // If the gap stagnates (e.g. warm start orthogonal to the Perron
        // component), restart from the all-ones vector once.
        if (!restarted && it - lastGapIt > 400 && gap > 0.9L * lastGap) {
            for (long double& v : x) v = 1.0L;
            restarted = true;
            lastGap = 1e300L;
            lastGapIt = it;
        } else if (gap < 0.9L * lastGap) {
            lastGap = gap;
            lastGapIt = it;
        }
        for (long long i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) { out.rho = 0.0; out.iters = it; return out; }
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    // final eigen-residual
    for (long long i = 0; i < N; ++i) {
        long double sum = 0.0L;
        for (int d = 0; d < dirs; ++d) {
            const int t = tgt[i][d];
            if (t >= 0) sum += static_cast<long double>(coef[i][d]) * x[t];
        }
        y[i] = sum;
    }
    long double mx = 0.0L, res = 0.0L;
    for (long long i = 0; i < N; ++i) mx = std::max(mx, std::fabs(y[i]));
    if (mx > 0.0L)
        for (long long i = 0; i < N; ++i)
            res = std::max(res, std::fabs(y[i] - static_cast<long double>(out.rho) * x[i]));
    out.residual = (mx > 0.0L) ? static_cast<double>(res / mx) : 0.0;
    // Collatz-Wielandt bounds for a nonnegative matrix and positive x:
    // min_i (M2 x)_i / x_i <= rho <= max_i (M2 x)_i / x_i.
    long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
    bool any = false;
    long long zeros = 0;
    for (long long i = 0; i < N; ++i) {
        if (!(x[i] > 0.0L)) { ++zeros; continue; }
        const long double r = y[i] / x[i];
        lo = std::min(lo, r);
        hi = std::max(hi, r);
        any = true;
    }
    out.zeros = zeros;
    out.rhoLow = any ? static_cast<double>(lo) : 0.0;
    out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
    return out;
}

struct CaseResult {
    std::string name;
    int dim = 2, L = 0;
    long long N = 0;
    int mPos = -1;
    int mErr4 = -1, mErr6 = -1;
    double mStar = 0.0;
    int mLo = -1, mHi = -1;
    double rhoLo = 0.0, rhoHi = 0.0;
    double rhoInf = 0.0;
    double minQPos = 0.0, minQStar = 0.0;
    double tSrc = 0.0;
    int itersToT = 0;
};

static CaseResult runCase(const Model& m, const std::vector<int>& watch,
                          bool verbose) {
    CaseResult cr;
    cr.dim = m.dim;
    cr.L = m.L;
    cr.N = m.size();
    cr.name = (m.dim == 2 ? "2D L=" : "3D L=") + std::to_string(m.L) +
              (m.b != 0.15 ? (" b=" + std::to_string(m.b).substr(0, 5))
                           : std::string()) +
              (m.aScale != 1.0 ? (" aScale=" + std::to_string(m.aScale).substr(0, 4))
                              : std::string());
    const int sx = m.L / 2, sy = m.L / 2, sz = (m.dim == 3) ? m.L / 2 : 1;
    const long long src = nodeIndex(m, sx, sy, sz);

    // 1) converged reference field T (Jacobi fixed point).
    // Relative residual is required: an absolute criterion leaves the deep
    // absorbing layers (tiny T) relatively inaccurate, which distorts q.
    std::vector<double> f(cr.N, 0.0), R(cr.N, 0.0);
    int itT = 0;
    double relResT = 0.0;
    for (; itT < 400000; ++itT) {
        residual(m, f, R);
        double mrRel = 0.0;
        for (long long i = 0; i < cr.N; ++i)
            mrRel = std::max(mrRel, std::fabs(R[i]) / std::max(f[i], 1e-300));
        relResT = mrRel;
        if (mrRel <= 1e-13) break;
        for (long long i = 0; i < cr.N; ++i) f[i] -= R[i];
    }
    cr.itersToT = itT;
    const std::vector<double> T = f;
    cr.tSrc = T[src];

    // 2) rho of the exact field (largest iteration budget: rho may sit close to 1)
    std::vector<long double> xw(cr.N, 1.0L);
    {
        RhoResult re = rhoOfField(m, T, xw, 50000);
        cr.rhoInf = re.rho;
        {
            std::cout << "  [exact] rho(unclamped)=" << std::scientific << std::setprecision(6)
                      << re.rho << " bounds=[" << re.rhoLow << "," << re.rhoHigh
                      << "] residual=" << re.residual << " iters=" << re.iters
                      << " zeros=" << re.zeros << std::fixed << "\n";
        }
        // The sampler clamps q to [1e-12, 1-1e-12]; M2 above (like Exp041-043)
        // uses the unclamped q.  Report the q range and the clamped-kernel rho.
        double minPosQ = 1e300;
        long long nBelowClamp = 0, nPos = 0;
        for (int z = 1; z <= m.gz(); ++z)
            for (int y = 1; y <= m.L; ++y)
                for (int x = 1; x <= m.L; ++x) {
                    double imp[6];
                    for (int d = 0; d < m.dirs; ++d) {
                        const int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                        if (!inDomain(m, nx, ny, nz)) imp[d] = (d == 1) ? 1.0 : 0.0;
                        else imp[d] = std::max(T[nodeIndex(m, nx, ny, nz)], 0.0);
                    }
                    double sumI = 0.0;
                    for (int d = 0; d < m.dirs; ++d) sumI += imp[d];
                    for (int d = 0; d < m.dirs; ++d) {
                        if (imp[d] <= 0.0) continue;
                        const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / m.dirs;
                        minPosQ = std::min(minPosQ, q);
                        ++nPos;
                        if (q < 1e-12) ++nBelowClamp;
                    }
                }
        std::vector<long double> xc(cr.N, 1.0L);
        RhoResult rc = rhoOfField(m, T, xc, 50000, true);
        {
            std::cout << "  [exact] min positive q=" << std::scientific
                      << std::setprecision(3) << minPosQ << ", below 1e-12: "
                      << nBelowClamp << " / " << nPos << std::fixed << "\n";
            std::cout << "  [exact] rho(q clamped as in the sampler)="
                      << std::scientific << std::setprecision(6) << rc.rho
                      << " bounds=[" << rc.rhoLow << "," << rc.rhoHigh
                      << "] residual=" << rc.residual << " iters=" << rc.iters
                      << " zeros=" << rc.zeros << std::fixed << "\n";
        }
    }

    // 3) thresholds m_pos, m(1e-4), m(1e-6) on max |f - T|
    f.assign(cr.N, 0.0);
    const int capErr = 64 * m.L + 256;
    for (int k = 1; k <= capErr; ++k) {
        jacobiStep(m, f, R);
        if (cr.mPos < 0) {
            bool allPos = true;
            for (double v : f)
                if (!(v > 0.0)) { allPos = false; break; }
            if (allPos) cr.mPos = k;
        }
        if (cr.mPos >= 0 && cr.mErr4 >= 0 && cr.mErr6 >= 0) break;
        double me = 0.0;
        for (long long i = 0; i < cr.N; ++i) me = std::max(me, std::fabs(f[i] - T[i]));
        if (cr.mErr4 < 0 && me < 1e-4) cr.mErr4 = k;
        if (cr.mErr6 < 0 && me < 1e-6) cr.mErr6 = k;
    }
    cr.minQPos = supportMinQ(m, fieldAt(m, cr.mPos));

    if (verbose) {
        std::cout << "--- " << cr.name << " (N=" << cr.N << ", bx=" << m.bx
                  << ", b=" << m.b << ", aScale=" << m.aScale << ") ---\n";
        std::cout << "  T_src=" << std::scientific << std::setprecision(6) << cr.tSrc
                  << ", Jacobi iters (rel.res " << relResT << "): " << itT
                  << std::fixed << "\n";
        std::cout << "  m_pos=" << cr.mPos << " (minQ=" << std::scientific
                  << std::setprecision(3) << cr.minQPos << std::fixed << ")"
                  << ", m(1e-4)=" << cr.mErr4 << ", m(1e-6)=" << cr.mErr6 << "\n";
        std::cout << "  rho(exact field)=" << std::scientific << std::setprecision(4)
                  << cr.rhoInf << std::fixed << "\n";
    }

    // 4) fixed watch points (cross-check against Exp041/042/043)
    for (int w : watch) {
        std::vector<double> Fw = fieldAt(m, w);
        RhoResult rw = rhoOfField(m, Fw, xw);
        if (verbose)
            std::cout << "  rho(m=" << w << ")=" << std::scientific
                      << std::setprecision(4) << rw.rho << " bounds=[" << rw.rhoLow
                      << "," << rw.rhoHigh << "] residual=" << rw.residual
                      << " iters=" << rw.iters << std::fixed << "\n";
    }

    // 5) locate m* = first m >= m_pos with rho(m) < 1 (geometric ladder + bisection)
    std::vector<long double> xr(cr.N, 1.0L);
    auto rhoAt = [&](int mm) {
        std::vector<double> Fm = fieldAt(m, mm);
        RhoResult rr = rhoOfField(m, Fm, xr);
        if (rr.rhoHigh > 0.0 &&
            (rr.rhoHigh - rr.rhoLow) / rr.rhoHigh > 1e-4)
            std::cout << "  WARN wide rho bounds at m=" << mm << ": ["
                      << std::scientific << std::setprecision(4) << rr.rhoLow
                      << "," << rr.rhoHigh << "] residual=" << rr.residual
                      << std::fixed << "\n";
        return rr.rho;
    };
    const int m0 = std::max(cr.mPos, 1);
    double r0 = rhoAt(m0);
    if (verbose)
        std::cout << "  ladder: m=" << m0 << " rho=" << std::scientific
                  << std::setprecision(4) << r0 << std::fixed << "\n";
    if (r0 < 1.0) {
        cr.mLo = std::max(1, m0 - 1);
        cr.mHi = m0;
        cr.rhoLo = std::numeric_limits<double>::infinity();
        cr.rhoHi = r0;
    } else {
        cr.mLo = m0;
        cr.rhoLo = r0;
        int cur = m0;
        while (cr.mHi < 0) {
            int next = std::max(cur + 1, static_cast<int>(std::ceil(cur * 1.10)));
            double r = rhoAt(next);
            if (verbose)
                std::cout << "  ladder: m=" << next << " rho=" << std::scientific
                          << std::setprecision(4) << r << std::fixed << "\n";
            if (r < 1.0) { cr.mHi = next; cr.rhoHi = r; }
            else { cr.mLo = next; cr.rhoLo = r; cur = next; }
        }
    }
    const int tol = std::max(1, static_cast<int>(std::ceil(0.002 * cr.mHi)));
    while (cr.mHi - cr.mLo > tol) {
        int mid = (cr.mLo + cr.mHi) / 2;
        double r = rhoAt(mid);
        if (verbose)
            std::cout << "  bisect: m=" << mid << " rho=" << std::scientific
                      << std::setprecision(4) << r << std::fixed << "\n";
        if (r < 1.0) { cr.mHi = mid; cr.rhoHi = r; }
        else { cr.mLo = mid; cr.rhoLo = r; }
    }
    {
        double llo = std::log10(std::max(cr.rhoLo, 1.0));
        double lhi = std::log10(std::max(cr.rhoHi, 1e-300));
        double t = (llo != lhi) ? llo / (llo - lhi) : 0.0;
        cr.mStar = cr.mLo + t * (cr.mHi - cr.mLo);
    }
    cr.minQStar = supportMinQ(m, fieldAt(m, cr.mHi));
    if (verbose) {
        std::cout << "  m* = " << std::setprecision(2) << cr.mStar << std::fixed
                  << " (bracket [" << cr.mLo << "," << cr.mHi << "], rho "
                  << std::scientific << std::setprecision(4) << cr.rhoLo << " -> "
                  << cr.rhoHi << std::fixed << ")\n";
        std::cout << "  minQ(m*)=" << std::scientific << std::setprecision(3)
                  << cr.minQStar << std::fixed << "\n";
    }
    // 6) tail beyond the crossing (characterise the curve)
    for (int k = 1; k <= 2; ++k) {
        int mt = cr.mHi + k * std::max(2, m.L / 8);
        double r = rhoAt(mt);
        if (verbose)
            std::cout << "  tail: m=" << mt << " rho=" << std::scientific
                      << std::setprecision(4) << r << std::fixed << "\n";
    }
    return cr;
}

struct Fit { double alpha = 0.0, C = 0.0, r2 = 0.0; };
static Fit logLogFit(const std::vector<std::pair<double, double>>& pts) {
    const int n = static_cast<int>(pts.size());
    double sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
    for (const auto& p : pts) {
        const double x = std::log(p.first), y = std::log(p.second);
        sx += x; sy += y; sxx += x * x; sxy += x * y; syy += y * y;
    }
    const double den = n * sxx - sx * sx;
    Fit fit;
    fit.alpha = (n * sxy - sx * sy) / den;
    const double intercept = (sy - fit.alpha * sx) / n;
    fit.C = std::exp(intercept);
    const double ssTot = syy - sy * sy / n;
    const double ssRes = syy - intercept * sy - fit.alpha * sxy;
    fit.r2 = (ssTot > 0.0) ? 1.0 - ssRes / ssTot : 1.0;
    return fit;
}

int main() {
    std::cout << "Exp044: scaling of the rho(M2)=1 boundary m* for zero-start Jacobi fields\n";
    std::cout << "Model: layered absorbing medium (boundary layers a=0.20, bulk a=0.10)";
    std::cout << ", barrier plane x=bx with strength b;\n";
    std::cout << "directions = 2*dim (2D 4 dirs, 3D 6 dirs), source at the center, score on the right face.\n";
    std::cout << "M2[i][j] = sum_{d->j} (s_i/dirs)^2/q_d(i); finite variance iff rho(M2)<1.\n";
    std::cout << "m* = first admissible m >= m_pos with rho(M2(m))<1; support requires m>=m_pos.\n";
    std::cout << std::setprecision(6) << std::fixed;

    std::vector<CaseResult> main2d, main3d;
    std::vector<std::pair<int, CaseResult>> vary2d, vary3d;

    auto makeModel = [](int dim, int L, double b, double aScale) {
        Model m;
        m.dim = dim;
        m.L = L;
        m.dirs = 2 * dim;
        m.bx = static_cast<int>(std::lround(0.625 * L));  // Exp041-043 used L=0.625
        m.b = b;
        m.aScale = aScale;
        return m;
    };

    std::cout << "\n=== cross-checks against Exp041/042/043 ===\n";
    {
        struct Ref { int dim, L; double tSrc, rhoExact; std::vector<std::pair<int, double>> rhoM; };
        std::vector<Ref> refs = {
            {2, 32, 8.08984e-06, 8.890e-01, {{49, 1.205}, {66, 0.977}}},
            {2, 64, 2.46313e-10, 8.969e-01, {{128, 1.023}, {176, 0.917}, {258, 0.897}}},
            {3, 16, 3.623608e-04, 8.695e-01, {{49, 0.892}, {79, 0.870}, {205, 0.870}}},
        };
        for (const Ref& r : refs) {
            Model m = makeModel(r.dim, r.L, 0.15, 1.0);
            std::vector<int> watch;
            for (const auto& p : r.rhoM) watch.push_back(p.first);
            CaseResult cr = runCase(m, watch, true);
            std::cout << "  CHECK " << (r.dim == 2 ? "2D" : "3D") << " L=" << r.L
                      << ": T_src rel.diff=" << std::scientific << std::setprecision(2)
                      << std::fabs(cr.tSrc - r.tSrc) / r.tSrc
                      << ", rho(exact)=" << cr.rhoInf << " vs ref " << r.rhoExact
                      << std::fixed << "\n";
        }
    }

    std::cout << "\n=== main scaling runs ===";
    std::cout << "\n[2D]";
    for (int L : {16, 32, 48, 64, 96, 128}) {
        Model m = makeModel(2, L, 0.15, 1.0);
        main2d.push_back(runCase(m, {}, true));
    }
    std::cout << "\n[3D]";
    for (int L : {8, 12, 16, 20, 24}) {
        Model m = makeModel(3, L, 0.15, 1.0);
        main3d.push_back(runCase(m, {}, true));
    }

    std::cout << "\n=== barrier / absorption variations ===\n";
    for (int dim : {2, 3}) {
        const int L = (dim == 2) ? 32 : 12;
        auto& out = (dim == 2) ? vary2d : vary3d;
        for (double b : {0.05, 0.15, 0.30}) {
            Model m = makeModel(dim, L, b, 1.0);
            out.push_back({static_cast<int>(std::lround(1000 * b)), runCase(m, {}, true)});
        }
        for (double as : {0.5, 2.0}) {
            Model m = makeModel(dim, L, 0.15, as);
            out.push_back({static_cast<int>(std::lround(1000 * as)), runCase(m, {}, true)});
        }
    }

    std::cout << "\n=== summary table (main runs) ===\n";
    std::cout << "| dim | L | N | m_pos | m(1e-4) | m(1e-6) | m* | m*/m_pos | m*/m(1e-6) | rho(exact) |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";
    auto printRow = [](const CaseResult& c) {
        std::cout << "| " << c.dim << "D | " << c.L << " | " << c.N << " | " << c.mPos
                  << " | " << c.mErr4 << " | " << c.mErr6 << " | " << std::setprecision(2)
                  << c.mStar << std::fixed << " | " << std::setprecision(2)
                  << (c.mPos > 0 ? c.mStar / c.mPos : 0.0) << " | "
                  << (c.mErr6 > 0 ? c.mStar / c.mErr6 : 0.0) << " | "
                  << std::scientific << std::setprecision(4) << c.rhoInf
                  << std::fixed << " |\n";
    };
    for (const CaseResult& c : main2d) printRow(c);
    for (const CaseResult& c : main3d) printRow(c);

    std::cout << "\n=== scaling fits m* = C * L^alpha ===\n";
    {
        std::vector<std::pair<double, double>> p2, p3;
        for (const CaseResult& c : main2d) p2.push_back({static_cast<double>(c.L), c.mStar});
        for (const CaseResult& c : main3d) p3.push_back({static_cast<double>(c.L), c.mStar});
        Fit f2 = logLogFit(p2), f3 = logLogFit(p3);
        std::cout << "2D: alpha=" << std::setprecision(3) << f2.alpha << " C=" << f2.C
                  << " R^2=" << f2.r2 << " (alpha_N = " << f2.alpha / 2.0 << " vs N=L^2)\n";
        std::cout << "3D: alpha=" << f3.alpha << " C=" << f3.C << " R^2=" << f3.r2
                  << " (alpha_N = " << f3.alpha / 3.0 << " vs N=L^3)\n";
    }

    std::cout << "\n=== variation summary (base L: 2D 32, 3D 12) ===\n";
    std::cout << "| dim | case | m_pos | m(1e-6) | m* | rho(exact) |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    auto printVar = [](const CaseResult& c) {
        std::cout << "| " << c.dim << "D | " << c.name << " | " << c.mPos << " | "
                  << c.mErr6 << " | " << std::setprecision(2) << c.mStar << " | "
                  << std::scientific << std::setprecision(4) << c.rhoInf
                  << std::fixed << " |\n";
    };
    for (const auto& p : vary2d) printVar(p.second);
    for (const auto& p : vary3d) printVar(p.second);

    std::cout << "\n=== notes ===\n";
    std::cout << "- rho is the dominant eigenvalue of M2 by damped power iteration (residual checked per run).\n";
    std::cout << "- m* is interpolated in log10(rho) inside the final bracket; the bracket itself is reported per run.\n";
    std::cout << "- m(1e-4)/m(1e-6) use max|f-T| (same error measure as Exp036/037); T is converged\n";
    std::cout << "  to a 1e-13 relative residual (absolute residual leaves the deep absorbing\n";
    std::cout << "  layers relatively inaccurate and distorts q there).\n";
    std::cout << "- support minQ is the same measure as Exp042/043 (unclamped q, required transitions only).\n";
    return 0;
}
