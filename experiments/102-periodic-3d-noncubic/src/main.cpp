// Exp102: periodic boundary check on 3D non-cubic boxes.
// Boxes 32x16x16, 16x32x16, 16x16x32 with absorbing / x-periodic /
// y-periodic faces. m_pos and m_cert from the certified rule
// (delay 1.25x, spacing 1.25, probe 40 gated at prev < 1.20, accept rhoHigh<=0.95).
// Expectation (Exp045/061/101): m_cert is controlled by gx and only x
// periodicity matters.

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

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    bool px = false, py = false, pz = false;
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
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) { if (m.px) nx = m.gx; else return -1; }
    else if (nx > m.gx) { if (m.px) nx = 1; else return -1; }
    if (ny < 1) { if (m.py) ny = m.gy; else return -1; }
    else if (ny > m.gy) { if (m.py) ny = 1; else return -1; }
    if (nz < 1) { if (m.pz) nz = m.gz; else return -1; }
    else if (nz > m.gz) { if (m.pz) nz = 1; else return -1; }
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
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) imp[d] = std::max(F[o], 0.0);
                    else if (st == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                const double sumI = imp[0] + imp[1] + imp[2] + imp[3] + imp[4] + imp[5];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    long long o = 0;
                    if (stepResolve(m, x, y, z, d, o) != 1) continue;
                    rows[i].push_back({static_cast<int>(o), fac * fac / q});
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
    std::cout << "Exp102: periodic boundary check on 3D non-cubic boxes\n";
    std::cout << "boxes 32x16x16, 16x32x16, 16x16x32 with absorbing / x-periodic / y-periodic faces\n";
    std::cout << "certified rule: delay 1.25x, spacing 1.25, probe 40 gated at prev < 1.20, accept rhoHigh<="
              << rhoTol << "\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Box { int gx, gy, gz; };
    const std::vector<Box> boxes = {{32, 16, 16}, {16, 32, 16}, {16, 16, 32}};
    struct Bc { std::string name; bool px, py; };
    const std::vector<Bc> bcs = {
        {"absorbing", false, false}, {"x periodic", true, false}, {"y periodic", false, true}};

    std::cout << "\n| box | boundary | m_pos | m_cert | certified | cert iters |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    for (const Box& bx : boxes)
        for (const Bc& bc : bcs) {
            Model m;
            m.gx = bx.gx; m.gy = bx.gy; m.gz = bx.gz;
            m.bx = static_cast<int>(std::lround(0.625 * bx.gx));
            m.px = bc.px; m.py = bc.py;
            CertScan cs = certScan(m, rhoTol);
            std::cout << "| " << bx.gx << "x" << bx.gy << "x" << bx.gz << " | " << bc.name
                      << " | " << cs.mPos << " | " << cs.mCert << " | [" << std::scientific
                      << std::setprecision(4) << cs.rhoLow << "," << cs.rhoHigh << "]"
                      << std::fixed << " | " << cs.iters << " |\n";
        }

    std::cout << "\n=== notes ===\n";
    std::cout << "- +x from x=gx scores; other faces wrap when periodic, else absorb with score 0.\n";
    std::cout << "- z is always absorbing here; the 16^3 cube results are in Exp061.\n";
    std::cout << "- the certificate is exact for any positive start; only cost differs.\n";
    return 0;
}
