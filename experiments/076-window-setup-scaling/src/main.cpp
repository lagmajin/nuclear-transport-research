// Exp076: cheap activation criterion for the RR/splitting window.
// The window (W=f, [0.1,4]) helped at maxW/T_ref=153 (3D periodic stop),
// hurt at 10.45 (line source, aScale=2) and never fired at 1.38 (2D 64x64).
// Criterion: activate iff a pilot run's maxW/T_ref exceeds theta=30.
// Two independent pilots per field; var*cost compared with never/always.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <chrono>
#include <numeric>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dim = 3;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    double aScale = 1.0;
    bool px = false, py = false, pz = false;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        aa *= aScale;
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
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
    rhs.assign(N, 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double imp[6];
                int st[6];
                long long dst[6];
                for (int d = 0; d < dirs; ++d) {
                    dst[d] = 0;
                    st[d] = stepResolve(m, x, y, z, d, dst[d]);
                    if (st[d] == 1) imp[d] = std::max(F[dst[d]], 0.0);
                    else if (st[d] == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    const double coeff = fac * fac / q;
                    if (st[d] == 0) rhs[i] += coeff;
                    else if (st[d] == 1) rows[i].push_back({static_cast<int>(dst[d]), coeff});
                }
            }
}

struct RhoResult { double rho = 0.0, rhoLow = 0.0, rhoHigh = 0.0; };

static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, int itMax = 40000) {
    std::vector<long double> x(N, 1.0L), y(N, 0.0L);
    RhoResult out;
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
        out.rhoLow = any ? static_cast<double>(lo) : 0.0;
        out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
        out.rho = out.rhoHigh;
        if (any && (hi - lo) <= 1e-9L * hi) break;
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

int main() {
    struct Bench { int L; int repeats; };
    const std::vector<Bench> benches = {{16, 5}, {20, 5}, {24, 5}};
    std::cout << "Exp076: window setup scaling (field + M2 + rho)\n";
    std::cout << "No dense reference solve or Monte Carlo is included.\n";
    for (const Bench& b : benches) {
        Model m;
        m.dim = 3; m.gx = b.L; m.gy = b.L; m.gz = b.L;
        m.dirs = 6; m.bx = b.L * 5 / 8; m.b = 0.15; m.aScale = 1.0;
        m.px = true; m.py = true; m.pz = true;
        const int N = static_cast<int>(m.size());
        const int steps = 2 * b.L;
        std::vector<double> times;
        double rho = 0.0;
        double minQ = 1.0;
        int supportFailures = 0;
        for (int rep = 0; rep < b.repeats; ++rep) {
            const auto start = std::chrono::steady_clock::now();
            std::vector<double> F(static_cast<size_t>(N), 0.0), R(static_cast<size_t>(N), 0.0);
            for (int k = 0; k < steps; ++k) jacobiStep(m, F, R);
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F, rows, rhs);
            const RhoResult rr = rhoOfRows(rows, N);
            const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count();
            times.push_back(us);
            rho = rr.rho;
            minQ = 1.0;
            supportFailures = 0;
            for (int z = 1; z <= m.gz; ++z)
                for (int y = 1; y <= m.gy; ++y)
                    for (int x = 1; x <= m.gx; ++x) {
                        double imp[6] = {};
                        int st[6] = {};
                        long long dst[6] = {};
                        double sum = 0.0;
                        for (int d = 0; d < m.dirs; ++d) {
                            st[d] = stepResolve(m, x, y, z, d, dst[d]);
                            imp[d] = st[d] == 1 ? F[static_cast<size_t>(dst[d])] : (st[d] == 0 ? 1.0 : 0.0);
                            sum += imp[d];
                        }
                        for (int d = 0; d < m.dirs; ++d) {
                            if (st[d] < 0) continue;
                            const double qd = (sum > 0.0) ? imp[d] / sum : 0.0;
                            if (!(qd > 0.0)) ++supportFailures;
                            else minQ = std::min(minQ, qd);
                        }
                    }
        }
        const double mean = std::accumulate(times.begin(), times.end(), 0.0) / times.size();
        const double minT = *std::min_element(times.begin(), times.end());
        const double maxT = *std::max_element(times.begin(), times.end());
        std::cout << "L=" << b.L << ", N=" << N << ", m=" << steps << ", repeats=" << b.repeats
                  << ", setup_us_mean=" << mean << ", min=" << minT << ", max=" << maxT
                  << ", rho=" << rho << ", min_q=" << minQ << ", support_failures=" << supportFailures << "\n";
    }
}





