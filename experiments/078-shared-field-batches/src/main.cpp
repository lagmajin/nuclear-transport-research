#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdint>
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

struct WalkOut {
    double score = 0.0;
    long long cost = 0;
};

// Window on pred = w*W(pos)/W(start): split above beta, RR below alpha.
static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I,
                          const std::vector<double>& W, double wRef,
                          double alpha, double beta,
                          int sx, int sy, int sz) {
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
                    if (U(rng) >= ps) break;  // killed
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

#include <numeric>

struct Measurement {
    double elapsedUs = 0.0;
    double maxRelativeSE = 0.0;
    double maxAbsZ = 0.0;
    double sumZ2 = 0.0;
};

struct Query {
    int x;
    int historiesOff;
    int historiesWindow;
};

static double elapsedUs(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - t).count();
}

// Counts are calibrated independently for each method and source.
// A query is a point source. The same medium, target, and field serve all queries.
static Measurement batch(const Model& m, const std::vector<double>& f,
                         const std::vector<double>& reference,
                         const std::array<Query, 3>& queries, int count,
                         bool window, std::uint64_t seed) {
    const auto start = std::chrono::steady_clock::now();
    Measurement result;
    for (int k = 0; k < count; ++k) {
        const Query& q = queries[k % queries.size()];
        const int idx = static_cast<int>(nodeIndex(m, q.x, m.gy / 2, m.gz / 2));
        const int n = window ? q.historiesWindow : q.historiesOff;
        std::mt19937_64 rng(seed + 0x9e3779b97f4a7c15ULL * (k + 1));
        double mean = 0.0, m2 = 0.0;
        for (int i = 1; i <= n; ++i) {
            const WalkOut w = runHistory(rng, m, f, f, f[idx],
                                         window ? 0.10 : 0.0,
                                         window ? 4.0 : 0.0,
                                         q.x, m.gy / 2, m.gz / 2);
            const double delta = w.score - mean;
            mean += delta / i;
            m2 += delta * (w.score - mean);
        }
        const double se = std::sqrt(m2 / (n - 1) / n);
        result.maxRelativeSE = std::max(result.maxRelativeSE, se / reference[idx]);
        const double z = se > 0.0 ? (mean - reference[idx]) / se : 0.0;
        result.maxAbsZ = std::max(result.maxAbsZ, std::fabs(z));
        result.sumZ2 += z * z;
    }
    result.elapsedUs = elapsedUs(start);
    return result;
}

static std::vector<double> makeField(const Model& m, int steps) {
    std::vector<double> f(static_cast<size_t>(m.size()), 0.0), r(f.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, r);
    return f;
}

static double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    return (n % 2) ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2.0;
}

struct Calibration {
    int histories;
    double relativeVariance;
    double halfVarianceRatio;
    double z;
};

static Calibration calibrate(const Model& m, const std::vector<double>& f,
                             const std::vector<double>& reference, int x, bool window) {
    constexpr int pilotN = 1000000;
    const int idx = static_cast<int>(nodeIndex(m, x, m.gy / 2, m.gz / 2));
    std::mt19937_64 rng(73410891ULL + x * 31ULL + (window ? 1ULL : 0ULL));
    double mean = 0.0, m2 = 0.0, halfMean = 0.0, halfM2 = 0.0;
    double firstVariance = 0.0;
    for (int i = 1; i <= pilotN; ++i) {
        const WalkOut w = runHistory(rng, m, f, f, f[idx], window ? 0.10 : 0.0,
                                     window ? 4.0 : 0.0, x, m.gy / 2, m.gz / 2);
        const double d = w.score - mean;
        mean += d / i;
        m2 += d * (w.score - mean);
        const int j = (i - 1) % (pilotN / 2) + 1;
        const double hd = w.score - halfMean;
        halfMean += hd / j;
        halfM2 += hd * (w.score - halfMean);
        if (i == pilotN / 2) {
            firstVariance = halfM2 / (pilotN / 2 - 1);
            halfMean = halfM2 = 0.0;
        }
    }
    const double variance = m2 / (pilotN - 1);
    const double secondVariance = halfM2 / (pilotN / 2 - 1);
    const double relVar = variance / (reference[idx] * reference[idx]);
    const int histories = std::max(2, static_cast<int>(std::ceil(relVar / 0.0001)));
    const double se = std::sqrt(variance / pilotN);
    return {histories, relVar, firstVariance > 0.0 ? secondVariance / firstVariance : 0.0,
            se > 0.0 ? (mean - reference[idx]) / se : 0.0};
}

int main() {
    Model m;
    m.px = m.py = m.pz = true;
    const std::vector<double> reference = makeField(m, 500);
    std::vector<double> residualCheck(reference.size());
    residual(m, reference, residualCheck);
    double maxResidual = 0.0;
    for (double r : residualCheck) maxResidual = std::max(maxResidual, std::fabs(r));
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Exp078 shared field batch benchmark\n";
    std::cout << "16^3 periodic, m=26, reference Jacobi=500, max residual="
              << std::scientific << maxResidual << std::fixed << "\n";
    const auto setupField = makeField(m, 26);
    std::array<Query, 3> queries = {{{4, 0, 0}, {8, 0, 0}, {12, 0, 0}}};
    const auto calStart = std::chrono::steady_clock::now();
    for (Query& q : queries) {
        const Calibration off = calibrate(m, setupField, reference, q.x, false);
        const Calibration win = calibrate(m, setupField, reference, q.x, true);
        q.historiesOff = off.histories;
        q.historiesWindow = win.histories;
        std::cout << "x=" << q.x << " H off/window=" << off.histories << "/" << win.histories
                  << " relative_variance=" << off.relativeVariance << "/" << win.relativeVariance
                  << " half_variance_ratio=" << off.halfVarianceRatio << "/" << win.halfVarianceRatio
                  << " pilot_z=" << off.z << "/" << win.z << "\n";
    }
    std::cout << "calibration_us=" << elapsedUs(calStart)
              << " (excluded from batch totals; 1M histories per method/source)\n";
    std::cout << "One warmup and seven measured pairs, alternating execution order.\n";
    for (int count : {3, 12, 48}) {
        std::vector<double> offTotal, winTotal, differences;
        double maxRelOff = 0.0, maxRelWin = 0.0, maxZOff = 0.0, maxZWin = 0.0;
        double z2Off = 0.0, z2Win = 0.0;
        std::cout << "\nK=" << count << "\n";
        for (int rep = -1; rep < 7; ++rep) {
            const auto t = std::chrono::steady_clock::now();
            const std::vector<double> f = makeField(m, 26);
            const double setup = elapsedUs(t);
            const std::uint64_t seed = 2026122400ULL + (rep + 1) * 1000ULL;
            Measurement off, win;
            if ((rep & 1) == 0) {
                off = batch(m, f, reference, queries, count, false, seed);
                win = batch(m, f, reference, queries, count, true, seed);
            } else {
                win = batch(m, f, reference, queries, count, true, seed);
                off = batch(m, f, reference, queries, count, false, seed);
            }
            if (rep < 0) continue;
            offTotal.push_back(setup + off.elapsedUs);
            winTotal.push_back(setup + win.elapsedUs);
            differences.push_back(off.elapsedUs - win.elapsedUs);
            maxRelOff = std::max(maxRelOff, off.maxRelativeSE);
            maxRelWin = std::max(maxRelWin, win.maxRelativeSE);
            maxZOff = std::max(maxZOff, off.maxAbsZ);
            maxZWin = std::max(maxZWin, win.maxAbsZ);
            z2Off += off.sumZ2;
            z2Win += win.sumZ2;
            std::cout << "rep=" << rep << " setup_us=" << setup
                      << " off_total_us=" << offTotal.back()
                      << " window_total_us=" << winTotal.back() << "\n";
        }
        const double meanDiff = std::accumulate(differences.begin(), differences.end(), 0.0) / differences.size();
        double sumSq = 0.0;
        for (double d : differences) sumSq += (d - meanDiff) * (d - meanDiff);
        const double sdDiff = std::sqrt(sumSq / (differences.size() - 1));
        std::cout << "median_total_us off/window=" << median(offTotal) << "/" << median(winTotal)
                  << " ratio=" << median(offTotal) / median(winTotal)
                  << " mean_paired_saving_us=" << meanDiff << " sd_paired_saving_us=" << sdDiff << "\n";
        std::cout << "max_relative_SE off/window=" << maxRelOff << "/" << maxRelWin
                  << " max_abs_z=" << maxZOff << "/" << maxZWin
                  << " mean_z_squared=" << z2Off / (7 * count) << "/" << z2Win / (7 * count) << "\n";
    }
}
