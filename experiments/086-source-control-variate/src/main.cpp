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

#include <fstream>
#include <numeric>

static std::vector<double> makeField(const Model& m, int steps) {
    std::vector<double> f(static_cast<size_t>(m.size()), 0.0), work(f.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, work);
    return f;
}

struct Stats {
    int n = 0;
    double mean = 0.0, m2 = 0.0;
    long long steps = 0;
    void add(double v, long long cost) {
        ++n;
        const double d = v - mean;
        mean += d / n;
        m2 += d * (v - mean);
        steps += cost;
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0.0; }
};

struct Estimate {
    double value = 0.0, variance = 0.0;
    long long steps = 0;
};

static Estimate run(const Model& m, const std::vector<double>& f, int method,
                    int roots, std::uint64_t seed) {
    constexpr std::array<int, 3> xs = {2, 8, 12};
    const int y = m.gy / 2, z = m.gz / 2;
    std::array<double, 3> control{};
    for (size_t j = 0; j < xs.size(); ++j) control[j] = f[nodeIndex(m, xs[j], y, z)];
    const double controlMean = std::accumulate(control.begin(), control.end(), 0.0) / 3.0;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> source(0, 2);
    Estimate e;
    if (method < 2) {
        Stats st;
        for (int i = 0; i < roots; ++i) {
            const int j = source(rng), x = xs[j];
            const WalkOut w = runHistory(rng, m, f, f, control[j], 0.0, 0.0, x, y, z);
            const double score = method == 1 ? w.score - control[j] + controlMean : w.score;
            st.add(score, w.cost);
        }
        e = {st.mean, st.variance() / roots, st.steps};
    } else {
        for (size_t j = 0; j < xs.size(); ++j) {
            Stats st;
            for (int i = 0; i < roots / 3; ++i) {
                const WalkOut w = runHistory(rng, m, f, f, control[j], 0.0, 0.0, xs[j], y, z);
                st.add(w.score, w.cost);
            }
            e.value += st.mean / 3.0;
            e.variance += st.variance() / (9.0 * st.n);
            e.steps += st.steps;
        }
    }
    return e;
}

int main() {
    constexpr int roots = 12000, trials = 200;
    constexpr std::array<int, 3> xs = {2, 8, 12};
    constexpr const char* names[] = {"random", "control", "stratified"};
    Model m;
    m.px = m.py = m.pz = true;
    const auto setupStart = std::chrono::steady_clock::now();
    const auto f = makeField(m, 26);
    const double setupUs = std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - setupStart).count();
    const auto ref = makeField(m, 500);
    std::vector<double> residualCheck(ref.size());
    residual(m, ref, residualCheck);
    double maxResidual = 0.0, truth = 0.0, fMean = 0.0;
    for (double r : residualCheck) maxResidual = std::max(maxResidual, std::fabs(r));
    for (int x : xs) {
        const auto idx = nodeIndex(m, x, m.gy / 2, m.gz / 2);
        truth += ref[idx] / 3.0;
        fMean += f[idx] / 3.0;
    }
    double between = 0.0, betweenResidual = 0.0;
    for (int x : xs) {
        const auto idx = nodeIndex(m, x, m.gy / 2, m.gz / 2);
        const double d = ref[idx] - truth;
        const double dr = ref[idx] - f[idx] - (truth - fMean);
        between += d * d / 3.0;
        betweenResidual += dr * dr / 3.0;
    }
    std::ofstream raw("experiments/086-source-control-variate/results/exp086-source-control-variate.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "trial,method,estimate,se,error,z,steps,elapsed_us\n";
    std::cout << std::setprecision(10);
    std::cout << "Exp086 source control variate\n";
    std::cout << "roots=" << roots << " trials=" << trials << " truth=" << truth
              << " control_mean=" << fMean << " setup_us=" << setupUs
              << " reference_residual=" << maxResidual << "\n";
    std::cout << "between_source_variance=" << between
              << " between_residual_variance=" << betweenResidual << "\n";
    std::array<double, 3> sumE{}, sumE2{}, sumVar{}, sumSteps{}, sumUs{};
    std::array<int, 3> covered{};
    for (int trial = 0; trial < trials; ++trial) {
        for (int order = 0; order < 3; ++order) {
            const int method = (order + trial) % 3;
            // Random and control use identical paths. Stratification uses an independent stream.
            const std::uint64_t seed = 8600000ULL + trial * 17ULL + (method == 2 ? 1ULL : 0ULL);
            const auto start = std::chrono::steady_clock::now();
            const Estimate e = run(m, f, method, roots, seed);
            const double us = std::chrono::duration<double, std::micro>(
                std::chrono::steady_clock::now() - start).count();
            const double error = e.value - truth, se = std::sqrt(e.variance);
            sumE[method] += error;
            sumE2[method] += error * error;
            sumVar[method] += e.variance;
            sumSteps[method] += static_cast<double>(e.steps);
            sumUs[method] += us;
            covered[method] += std::fabs(error) <= 1.96 * se;
            raw << trial << ',' << names[method] << ',' << e.value << ',' << se << ','
                << error << ',' << (se > 0.0 ? error / se : 0.0) << ',' << e.steps << ',' << us << '\n';
        }
    }
    for (int j = 0; j < 3; ++j)
        std::cout << names[j] << " bias=" << sumE[j] / trials
                  << " rmse=" << std::sqrt(sumE2[j] / trials)
                  << " mean_variance=" << sumVar[j] / trials
                  << " coverage95=" << covered[j] << "/" << trials
                  << " mean_steps=" << sumSteps[j] / trials
                  << " mean_us=" << sumUs[j] / trials << "\n";
}
