// Exp101: periodic boundary effects on 2D non-cubic shapes.
// Shapes 32x64, 64x32, 96x48 with absorbing / x-periodic / y-periodic faces.
// Measures m_pos and m_cert with the certified rule (delay 1.25x, spacing
// 1.25, probe 40 gated at prev upper bound < 1.20, accept rhoHigh <= 0.95).
// Expectation from Exp045/061: m_pos and m_cert are controlled by gx, and
// only x periodicity matters.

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

struct ModelG {
    int gx = 32, gy = 32;
    int bx = 20;
    double b = 0.15;
    bool px = false, py = false;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

// -1 lost, 0 scored exit, 1 in-domain (out set)
static inline int stepResolve(const ModelG& m, int x, int y, int d, int& ox, int& oy) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x, ny = y;
    if (d == 0) { nx = x - 1; if (nx < 1) { if (m.px) nx = m.gx; else return -1; } }
    else if (d == 1) nx = x + 1;
    else if (d == 2) { ny = y - 1; if (ny < 1) { if (m.py) ny = m.gy; else return -1; } }
    else { ny = y + 1; if (ny > m.gy) { if (m.py) ny = 1; else return -1; } }
    ox = nx; oy = ny;
    return 1;
}

static void residual(const ModelG& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    for (int y0 = 0; y0 < m.gy; ++y0)
        for (int x0 = 0; x0 < m.gx; ++x0) {
            const int i = IDXg(x0 + 1, y0 + 1, m.gx);
            double sum = 0.0;
            for (int d = 0; d < 4; ++d) {
                int ox = 0, oy = 0;
                if (stepResolve(m, x0 + 1, y0 + 1, d, ox, oy) == 1)
                    sum += f[IDXg(ox, oy, m.gx)];
            }
            const double si = m.s(x0 + 1, y0 + 1);
            const double bi = (x0 == m.gx - 1) ? si / 4.0 : 0.0;
            R[i] = (f[i] - (si / 4.0) * sum) - bi;
        }
}
static void jacobiStep(const ModelG& m, std::vector<double>& f, std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

static void buildM2(const ModelG& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows) {
    const int N = m.gx * m.gy;
    rows.assign(N, {});
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            const int i = IDXg(x, y, m.gx);
            double imp[4];
            for (int d = 0; d < 4; ++d) {
                int ox = 0, oy = 0;
                const int st = stepResolve(m, x, y, d, ox, oy);
                if (st == 1) imp[d] = std::max(F[IDXg(ox, oy, m.gx)], 0.0);
                else if (st == 0) imp[d] = 1.0;
                else imp[d] = 0.0;
            }
            double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            const double si = m.s(x, y);
            const double fac = si / 4.0;
            for (int d = 0; d < 4; ++d) {
                if (imp[d] <= 0.0) continue;
                const double q = (sumI > 0.0) ? imp[d] / sumI : 0.25;
                int ox = 0, oy = 0;
                const int st = stepResolve(m, x, y, d, ox, oy);
                if (st != 1) continue;
                rows[i].push_back({IDXg(ox, oy, m.gx), fac * fac / q});
            }
        }
}

struct CertOut { int iters = 0; double rhoLow = 0.0, rhoHigh = 0.0; bool decided = false, accept = false; };

static CertOut certify(const std::vector<std::vector<std::pair<int, double>>>& rows,
                       int N, std::vector<long double>& x, double decideAt, int itMax) {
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
    return out;
}

struct CertScan { int mPos = -1, mCert = -1; long long iters = 0; double rhoLow = 0.0, rhoHigh = 0.0; };

static CertScan certScan(const ModelG& m, double rhoTol) {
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
            if (allPos) { out.mPos = k; nextCheck = std::max(k + 1, static_cast<int>(std::ceil(1.25 * k))); }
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
                out.rhoLow = used.rhoLow;
                out.rhoHigh = used.rhoHigh;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

int main() {
    const double rhoTol = 0.95;
    std::cout << "Exp101: periodic boundary effects on 2D non-cubic shapes\n";
    std::cout << "shapes 32x64, 64x32, 96x48 with absorbing / x-periodic / y-periodic faces\n";
    std::cout << "certified rule: delay 1.25x, spacing 1.25, probe 40 gated at prev < 1.20, accept rhoHigh<="
              << rhoTol << "\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Shape { int gx, gy; };
    const std::vector<Shape> shapes = {{32, 64}, {64, 32}, {96, 48}};
    struct Bc { std::string name; bool px, py; };
    const std::vector<Bc> bcs = {
        {"absorbing", false, false}, {"x periodic", true, false}, {"y periodic", false, true}};

    std::cout << "\n| shape | boundary | m_pos | m_cert | certified | cert iters |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    for (const Shape& sh : shapes)
        for (const Bc& bc : bcs) {
            ModelG m;
            m.gx = sh.gx; m.gy = sh.gy;
            m.bx = static_cast<int>(std::lround(0.625 * sh.gx));
            m.px = bc.px; m.py = bc.py;
            CertScan cs = certScan(m, rhoTol);
            std::cout << "| " << sh.gx << "x" << sh.gy << " | " << bc.name << " | " << cs.mPos
                      << " | " << cs.mCert << " | [" << std::scientific << std::setprecision(4)
                      << cs.rhoLow << "," << cs.rhoHigh << "]" << std::fixed << " | "
                      << cs.iters << " |\n";
        }

    std::cout << "\n=== notes ===\n";
    std::cout << "- +x from x=gx scores; other faces wrap when periodic, else absorb with score 0.\n";
    std::cout << "- from Exp045/061: m_pos and m_cert are controlled by gx, so only x periodicity\n";
    std::cout << "  is expected to matter (m_pos ~ gx/2+1, m_cert reduced).\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
