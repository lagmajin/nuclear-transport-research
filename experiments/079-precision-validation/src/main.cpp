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

static double elapsedUs(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - t).count();
}

static std::vector<double> makeField(const Model& m, int steps) {
    std::vector<double> f(static_cast<size_t>(m.size()), 0.0), r(f.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, r);
    return f;
}

#include <fstream>
#include <numeric>

struct Stats {
    int n = 0;
    double mean = 0.0;
    double m2 = 0.0;
    double maxScore = 0.0;
    void add(double v) {
        ++n;
        const double d = v - mean;
        mean += d / n;
        m2 += d * (v - mean);
        maxScore = std::max(maxScore, std::fabs(v));
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0.0; }
    double se() const { return std::sqrt(variance() / n); }
};

static std::uint64_t mixSeed(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static Stats sample(const Model& m, const std::vector<double>& f, int x,
                    bool window, int n, std::uint64_t seed) {
    const int idx = static_cast<int>(nodeIndex(m, x, m.gy / 2, m.gz / 2));
    std::mt19937_64 rng(mixSeed(seed));
    Stats st;
    for (int i = 0; i < n; ++i) {
        const WalkOut w = runHistory(rng, m, f, f, f[idx], window ? 0.10 : 0.0,
                                     window ? 4.0 : 0.0, x, m.gy / 2, m.gz / 2);
        st.add(w.score);
    }
    return st;
}

static void writeRow(std::ofstream& raw, const char* phase, int x, bool window,
                     int rep, const Stats& st, double truth) {
    const double se = st.se();
    raw << phase << ',' << x << ',' << (window ? "window" : "off") << ',' << rep
        << ',' << st.n << ',' << st.mean << ',' << st.variance() / (truth * truth)
        << ',' << se / truth << ',' << (se > 0.0 ? (st.mean - truth) / se : 0.0)
        << ',' << st.maxScore / truth << '\n';
}

int main() {
    constexpr int pilotN = 1000000;
    constexpr int pilotBatches = 3;
    constexpr int validationBatches = 100;
    constexpr double targetRSE = 0.01;
    Model m;
    m.px = m.py = m.pz = true;
    const auto ref = makeField(m, 500);
    std::vector<double> r(ref.size());
    residual(m, ref, r);
    double maxResidual = 0.0;
    for (double v : r) maxResidual = std::max(maxResidual, std::fabs(v));
    const auto setupStart = std::chrono::steady_clock::now();
    const auto f = makeField(m, 26);
    const double setupUs = elapsedUs(setupStart);
    std::ofstream raw("experiments/079-precision-validation/results/exp079-precision-validation.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "phase,x,method,rep,histories,mean,relative_variance,relative_se,z,max_score_over_truth\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Exp079 independent precision validation\n";
    std::cout << "16^3 periodic, m=26, reference residual=" << std::scientific << maxResidual
              << std::fixed << ", setup_us=" << setupUs << "\n";
    std::cout << "3 independent 1M pilot batches, 100 independent validation batches.\n";
    for (int x : {4, 8, 12}) {
        for (bool window : {false, true}) {
            const int idx = static_cast<int>(nodeIndex(m, x, m.gy / 2, m.gz / 2));
            const double truth = ref[idx];
            double maxRelVar = 0.0, sumRelVar = 0.0;
            const auto pilotStart = std::chrono::steady_clock::now();
            std::cout << "\nx=" << x << " method=" << (window ? "window" : "off")
                      << " pilot_relative_variances=";
            for (int p = 0; p < pilotBatches; ++p) {
                const std::uint64_t seed = 1000000ULL + x * 1000ULL + (window ? 100ULL : 0ULL) + p;
                const Stats st = sample(m, f, x, window, pilotN, seed);
                const double rv = st.variance() / (truth * truth);
                maxRelVar = std::max(maxRelVar, rv);
                sumRelVar += rv;
                writeRow(raw, "pilot", x, window, p, st, truth);
                std::cout << (p ? "/" : "") << rv;
            }
            const double pilotUs = elapsedUs(pilotStart);
            const int n = std::max(2, static_cast<int>(std::ceil(maxRelVar / (targetRSE * targetRSE))));
            int cover = 0, within3 = 0;
            double sumE = 0.0, sumE2 = 0.0, sumSE = 0.0, maxZ = 0.0;
            const auto validationStart = std::chrono::steady_clock::now();
            for (int p = 0; p < validationBatches; ++p) {
                const std::uint64_t seed = 10000000ULL + x * 1000ULL + (window ? 100ULL : 0ULL) + p;
                const Stats st = sample(m, f, x, window, n, seed);
                const double e = (st.mean - truth) / truth;
                const double se = st.se() / truth;
                const double z = se > 0.0 ? e / se : 0.0;
                if (std::fabs(e) <= 1.96 * se) ++cover;
                if (std::fabs(z) <= 3.0) ++within3;
                sumE += e;
                sumE2 += e * e;
                sumSE += se;
                maxZ = std::max(maxZ, std::fabs(z));
                writeRow(raw, "validation", x, window, p, st, truth);
            }
            const double validationUs = elapsedUs(validationStart);
            const double coverage = static_cast<double>(cover) / validationBatches;
            const double z95 = 1.96, zz = z95 * z95;
            const double center = (coverage + zz / (2.0 * validationBatches)) / (1.0 + zz / validationBatches);
            const double half = z95 * std::sqrt(coverage * (1.0 - coverage) / validationBatches
                              + zz / (4.0 * validationBatches * validationBatches)) / (1.0 + zz / validationBatches);
            std::cout << " mean=" << sumRelVar / pilotBatches << " H=" << n
                      << " pilot_ms=" << pilotUs / 1000.0 << " validation_ms=" << validationUs / 1000.0
                      << "\nrelative_bias=" << sumE / validationBatches
                      << " relative_RMSE=" << std::sqrt(sumE2 / validationBatches)
                      << " mean_relative_SE=" << sumSE / validationBatches
                      << " coverage95=" << cover << "/" << validationBatches
                      << " Wilson95=[" << center - half << "," << center + half << "]"
                      << " within3=" << within3 << "/" << validationBatches << " max_abs_z=" << maxZ << "\n";
        }
    }
}
