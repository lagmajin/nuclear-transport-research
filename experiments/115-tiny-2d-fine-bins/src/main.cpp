// Exp113: the validated tiny second-moment operator in a small 2D case.
// 2D 4x4 grid, absorbing y/left faces, scoring exit at x=gx, barrier x=3.
// nb=4 log bins over [0.1,4] -> 16*4 = 64 states.
// Collatz-certified rho of the windowed operator, dense u vs MC
// (E[sum W^2] for the no-cross operator; E[(sum W)^2] for reference).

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

struct Model2 {
    int gx = 4, gy = 4;
    int bx = 3;
    double b = 0.15;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDX(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

// direction resolve in 2D: -1 lost, 0 scored exit, 1 in-domain
static inline int stepResolve(const Model2& m, int x, int y, int d, int& ox, int& oy) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x, ny = y;
    if (d == 0) nx = x - 1;
    else if (d == 1) nx = x + 1;
    else if (d == 2) ny = y - 1;
    else ny = y + 1;
    if (nx < 1 || nx > m.gx || ny < 1 || ny > m.gy) return -1;
    ox = nx;
    oy = ny;
    return 1;
}

static void jacobiStep(const Model2& m, std::vector<double>& f, std::vector<double>& R) {
    const int N = m.gx * m.gy;
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            const int i = IDX(x, y, m.gx);
            double sum = 0.0;
            for (int d = 0; d < 4; ++d) {
                int ox = 0, oy = 0;
                if (stepResolve(m, x, y, d, ox, oy) == 1) sum += f[IDX(ox, oy, m.gx)];
            }
            const double si = m.s(x, y);
            const double bi = (x == m.gx) ? si / 4.0 : 0.0;
            R[i] = (f[i] - (si / 4.0) * sum) - bi;
        }
    for (int i = 0; i < N; ++i) f[i] -= R[i];
}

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

struct Built {
    std::vector<double> A;
    std::vector<double> rhs;
    int D = 0;
};

// windowed second-moment operator on (node, log bin) states
static Built build(const Model2& m, const std::vector<double>& F, int nb, bool window = true) {
    Built out;
    const int N = m.gx * m.gy;
    out.D = N * nb;
    const int D = out.D;
    const double alpha = 0.1, beta = 4.0;
    const double logAlpha = std::log(alpha), span = std::log(beta) - logAlpha;
    std::vector<double> logW(nb);
    for (int b = 0; b < nb; ++b) logW[b] = logAlpha + span * b / (nb - 1);
    auto binOf = [&](double lw) {
        int b = static_cast<int>(std::llround((lw - logAlpha) / span * (nb - 1)));
        return std::min(std::max(b, 0), nb - 1);
    };
    out.A.assign(static_cast<size_t>(D) * D, 0.0);
    out.rhs.assign(D, 0.0);

    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            const int i = IDX(x, y, m.gx);
            const double si = m.s(x, y);
            const double fac = si / 4.0;
            double imp[4];
            for (int d = 0; d < 4; ++d) {
                int ox = 0, oy = 0;
                const int st = stepResolve(m, x, y, d, ox, oy);
                if (st == 1) imp[d] = std::max(F[IDX(ox, oy, m.gx)], 0.0);
                else if (st == 0) imp[d] = 1.0;
                else imp[d] = 0.0;
            }
            const double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            for (int d = 0; d < 4; ++d) {
                if (imp[d] <= 0.0) continue;
                const double q = (sumI > 0.0) ? imp[d] / sumI : 0.25;
                const double m2 = (fac * fac) / q;
                int ox = 0, oy = 0;
                const int st = stepResolve(m, x, y, d, ox, oy);
                for (int b = 0; b < nb; ++b) {
                    const size_t r = static_cast<size_t>(i) * nb + b;
                    if (st == 0) {
                        out.rhs[r] += m2;
                        continue;
                    }
                    if (st == -1) continue;
                    const int j = IDX(ox, oy, m.gx);
                    const double logRatio = std::log(fac / q) +
                                            std::log(std::max(F[j], 1e-300)) -
                                            std::log(std::max(F[i], 1e-300));
                    const double wp = std::exp(logW[b] + logRatio);
                    double g = 1.0, wpp = wp;
                    if (window && wp > beta) {
                        int ns = static_cast<int>(std::ceil(wp / beta));
                        if (ns > 64) ns = 64;
                        g = 1.0 / ns;
                        wpp = wp / ns;
                    } else if (window && wp < alpha) {
                        const double ps = wp / alpha;
                        g = 1.0 / ps;
                        wpp = alpha;
                    }
                    const int tb = binOf(std::log(wpp));
                    out.A[r * D + static_cast<size_t>(j) * nb + tb] += m2 * g;
                }
            }
        }
    return out;
}

static void collatz(const std::vector<double>& A, int D, double& lo, double& hi) {
    std::vector<long double> x(D, 1.0L), y(D, 0.0L);
    lo = 0.0;
    hi = 0.0;
    for (int it = 0; it < 40000; ++it) {
        for (int i = 0; i < D; ++i) {
            long double s = 0.0L;
            for (int j = 0; j < D; ++j) s += A[static_cast<size_t>(i) * D + j] * x[j];
            y[i] = s;
        }
        long double l = std::numeric_limits<long double>::infinity(), h = 0.0L;
        for (int i = 0; i < D; ++i) {
            if (!(x[i] > 0.0L)) continue;
            const long double r = y[i] / x[i];
            l = std::min(l, r);
            h = std::max(h, r);
        }
        lo = static_cast<double>(l);
        hi = static_cast<double>(h);
        if ((h - l) <= 1e-12L * h) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        for (int i = 0; i < D; ++i) x[i] = std::fabs(x[i]) / nm;
    }
}

// MC: E[sum W^2] and E[(sum W)^2] of the windowed walk
static void mcBoth(const Model2& m, const std::vector<double>& F, long long H,
                   std::uint64_t seed, double& eSumSq, double& eSum2) {
    const double alpha = 0.1, beta = 4.0;
    const int sx = m.gx / 2, sy = m.gy / 2;
    const double wRef = F[IDX(sx, sy, m.gx)];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long double sumSq = 0.0L, sum2 = 0.0L;
    for (long long h = 0; h < H; ++h) {
        struct P { int x, y; double w; };
        std::vector<P> st;
        st.push_back({sx, sy, 1.0});
        double s2 = 0.0, ss = 0.0;
        while (!st.empty()) {
            P p = st.back();
            st.pop_back();
            while (true) {
                double w = p.w * m.s(p.x, p.y);
                double imp[4];
                int stt[4];
                int ox[4] = {0, 0, 0, 0}, oy[4] = {0, 0, 0, 0};
                for (int d = 0; d < 4; ++d) {
                    stt[d] = stepResolve(m, p.x, p.y, d, ox[d], oy[d]);
                    if (stt[d] == 1) imp[d] = F[IDX(ox[d], oy[d], m.gx)];
                    else if (stt[d] == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                double sumI = 0.0;
                for (int d = 0; d < 4; ++d) { if (imp[d] < 0.0) imp[d] = 0.0; sumI += imp[d]; }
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
                if (stt[dir] == 0) { s2 += w * w; ss += w; break; }
                if (stt[dir] == -1) break;
                const int nx = ox[dir], ny = oy[dir];
                const double pred = w * F[IDX(nx, ny, m.gx)] / wRef;
                if (pred > beta) {
                    int ns = static_cast<int>(std::ceil(pred / beta));
                    if (ns > 64) ns = 64;
                    for (int k = 1; k < ns; ++k) st.push_back({nx, ny, w / ns});
                    w /= ns;
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
                p.x = nx;
                p.y = ny;
                p.w = w;
            }
        }
        sumSq += s2;
        sum2 += static_cast<long double>(ss) * ss;
    }
    eSumSq = static_cast<double>(sumSq / H);
    eSum2 = static_cast<double>(sum2 / H);
}

int main() {
    const int S = 5;
    const long long H = 100000;

    std::cout << "Exp115: is the 2D finiteness certificate a binning artifact? (nb=4..32, m=4)\n";
    std::cout << "Collatz-certified rho, dense u vs MC E[sum W^2] (no-cross) and E[(sum W)^2]\n";
    std::cout << "S=" << S << " x H=" << H << " histories\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model2 m;
    const int N = m.gx * m.gy;
    // exact adjoint T
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            const int i = IDX(x, y, m.gx);
            const double si = m.s(x, y);
            atT(i, i) = 1.0;
            for (int d = 0; d < 4; ++d) {
                int ox = 0, oy = 0;
                const int st = stepResolve(m, x, y, d, ox, oy);
                if (st == 1) atT(i, IDX(ox, oy, m.gx)) -= si / 4.0;
                else if (st == 0) bvec[i] += si / 4.0;
            }
        }
    std::vector<double> T = solveLinear(N, AT, bvec);
    const double tRef = T[IDX(m.gx / 2, m.gy / 2, m.gx)];

    std::cout << "\nT_ref=" << std::scientific << std::setprecision(5) << tRef << std::fixed
              << "\n\n| m | nb | D | rho analog | rho window [lo, hi] | <1? | u dense/T^2 | MC sumW^2/T^2 | MC (sumW)^2/T^2 |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";

    std::vector<double> f(N, 0.0), R(N, 0.0);
    int cur = 0;
    for (int mm : {4}) {
        while (cur < mm) { jacobiStep(m, f, R); ++cur; }
        double rhoAnalog = 0.0;
        {
            Built a0 = build(m, f, 1, false);
            double l = 0.0, h = 0.0;
            collatz(a0.A, a0.D, l, h);
            rhoAnalog = h;
        }
        for (int nb : {4, 8, 16, 32}) {
            Built bb = build(m, f, nb);
            double lo = 0.0, hi = 0.0;
            collatz(bb.A, bb.D, lo, hi);
            std::vector<double> Im = bb.A;
            for (int i = 0; i < bb.D; ++i)
                for (int j = 0; j < bb.D; ++j)
                    Im[static_cast<size_t>(i) * bb.D + j] =
                        ((i == j) ? 1.0 : 0.0) - bb.A[static_cast<size_t>(i) * bb.D + j];
            std::vector<double> u = solveLinear(bb.D, Im, bb.rhs);
            const int src = IDX(m.gx / 2, m.gy / 2, m.gx);
            const double logAlpha = std::log(0.1), span = std::log(4.0) - logAlpha;
            int sb = static_cast<int>(std::llround((0.0 - logAlpha) / span * (nb - 1)));
            sb = std::min(std::max(sb, 0), nb - 1);
            const double uSrc = u[static_cast<size_t>(src) * nb + sb];
            double mcSq = 0.0, mc2 = 0.0;
            mcBoth(m, f, H, 777, mcSq, mc2);
            std::cout << "| " << mm << " | " << nb << " | " << bb.D << " | " << std::setprecision(4) << rhoAnalog << " | ["
                      << std::scientific << std::setprecision(6) << lo << ", " << hi << "]"
                      << std::fixed << " | " << ((hi < 1.0) ? "yes" : "no") << " | "
                      << std::scientific << std::setprecision(4) << uSrc / (tRef * tRef)
                      << " | " << mcSq / (tRef * tRef) << " | " << mc2 / (tRef * tRef)
                      << std::fixed << " |\n";
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- the no-cross operator should match MC sumW^2; MC (sumW)^2 is the full\n";
    std::cout << "  second moment, which additionally needs the (blocked) cross terms.\n";
    std::cout << "- Collatz [lo,hi] with hi<1 certifies a finite second moment.\n";
    return 0;
}
