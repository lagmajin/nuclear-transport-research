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

#include <fstream>

constexpr std::array<int, 3> XS = {2, 8, 12};
constexpr std::array<std::array<int, 3>, 4> WEIGHTS = {{{1, 1, 1}, {16, 3, 1}, {1, 3, 16}, {2, 16, 2}}};

struct Estimate {
    double value = 0.0, variance = 0.0;
    long long steps = 0;
};

static Estimate query(const Model& m, const std::vector<double>& f, int kind,
                      int method, std::uint64_t seed) {
    constexpr int roots = 12000;
    const auto& w = WEIGHTS[kind];
    const int total = w[0] + w[1] + w[2];
    const int y = m.gy / 2, z = m.gz / 2;
    std::array<double, 3> control{};
    double controlMean = 0.0;
    for (size_t j = 0; j < XS.size(); ++j) {
        control[j] = f[nodeIndex(m, XS[j], y, z)];
        controlMean += static_cast<double>(w[j]) / total * control[j];
    }
    std::mt19937_64 rng(seed);
    Estimate e;
    if (method < 2) {
        std::discrete_distribution<int> source(w.begin(), w.end());
        Stats st;
        for (int i = 0; i < roots; ++i) {
            const int j = source(rng);
            const WalkOut out = runHistory(rng, m, f, f, control[j], 0.0, 0.0, XS[j], y, z);
            st.add(method == 1 ? out.score - control[j] + controlMean : out.score, out.cost);
        }
        e = {st.mean, st.variance() / roots, st.steps};
    } else {
        for (size_t j = 0; j < XS.size(); ++j) {
            const int n = roots * w[j] / total;
            const double p = static_cast<double>(w[j]) / total;
            Stats st;
            for (int i = 0; i < n; ++i) {
                const WalkOut out = runHistory(rng, m, f, f, control[j], 0.0, 0.0, XS[j], y, z);
                st.add(out.score, out.cost);
            }
            e.value += p * st.mean;
            e.variance += p * p * st.variance() / n;
            e.steps += st.steps;
        }
    }
    return e;
}

static double median(std::vector<double> x) {
    std::sort(x.begin(), x.end());
    const size_t n = x.size();
    return (n % 2) ? x[n / 2] : 0.5 * (x[n / 2 - 1] + x[n / 2]);
}

int main() {
    constexpr int repeats = 7, maxK = 64;
    constexpr const char* names[] = {"random", "control", "stratified"};
    Model m;
    m.px = m.py = m.pz = true;
    const auto reference = makeField(m, 500);
    std::array<double, 4> truths{};
    for (size_t k = 0; k < WEIGHTS.size(); ++k) {
        const auto& w = WEIGHTS[k];
        const int total = w[0] + w[1] + w[2];
        for (size_t j = 0; j < XS.size(); ++j)
            truths[k] += static_cast<double>(w[j]) / total
                       * reference[nodeIndex(m, XS[j], m.gy / 2, m.gz / 2)];
    }
    std::ofstream batches("experiments/095-mixture-query-batches/results/exp095-batches.csv");
    std::ofstream queries("experiments/095-mixture-query-batches/results/exp095-queries.csv");
    if (!batches || !queries) return 1;
    batches << std::setprecision(17) << "K,repeat,method,setup_us,query_us,total_us,steps,calibration_us\n";
    queries << std::setprecision(17) << "K,repeat,method,query,weight_case,truth,estimate,se,relative_error,steps\n";
    std::cout << std::setprecision(9) << "Exp095 repeated mixture query batches\n"
              << "12000 roots/query, 7 paired repeats plus warmup, no calibration (fixed coefficient and strata)\n";
    for (int count : {1, 4, 16, 64}) {
        std::array<std::vector<double>, 3> totals, setups, queryTimes;
        std::array<double, 3> sqError{}, sqSE{}, steps{};
        std::array<int, 3> coverage{};
        std::cout << "\nK=" << count << "\n";
        for (int rep = -1; rep < repeats; ++rep) {
            for (int order = 0; order < 3; ++order) {
                const int method = (order + rep + 3) % 3;
                const auto begin = std::chrono::steady_clock::now();
                const auto f = makeField(m, 26);
                const auto setupEnd = std::chrono::steady_clock::now();
                std::vector<Estimate> result;
                result.reserve(maxK);
                for (int j = 0; j < count; ++j) {
                    const std::uint64_t seed = 950000000ULL + static_cast<std::uint64_t>(count) * 100000ULL
                        + static_cast<std::uint64_t>(rep + 1) * 1000ULL
                        + static_cast<std::uint64_t>(j) * 2ULL + (method == 2 ? 1ULL : 0ULL);
                    result.push_back(query(m, f, j % 4, method, seed));
                }
                const auto end = std::chrono::steady_clock::now();
                if (rep < 0) continue;
                const double setup = std::chrono::duration<double, std::micro>(setupEnd - begin).count();
                const double queryUs = std::chrono::duration<double, std::micro>(end - setupEnd).count();
                const double total = std::chrono::duration<double, std::micro>(end - begin).count();
                setups[method].push_back(setup);
                queryTimes[method].push_back(queryUs);
                totals[method].push_back(total);
                long long batchSteps = 0;
                for (int j = 0; j < count; ++j) {
                    const Estimate& e = result[j];
                    const double truth = truths[j % 4], se = std::sqrt(e.variance);
                    const double err = (e.value - truth) / truth;
                    sqError[method] += err * err;
                    sqSE[method] += e.variance / (truth * truth);
                    coverage[method] += std::fabs(e.value - truth) <= 1.96 * se;
                    batchSteps += e.steps;
                    queries << count << ',' << rep << ',' << names[method] << ',' << j << ','
                            << j % 4 << ',' << truth << ',' << e.value << ',' << se << ','
                            << err << ',' << e.steps << '\n';
                }
                steps[method] += static_cast<double>(batchSteps);
                batches << count << ',' << rep << ',' << names[method] << ',' << setup << ','
                        << queryUs << ',' << total << ',' << batchSteps << ",0\n";
            }
        }
        const double n = static_cast<double>(repeats * count);
        for (int method = 0; method < 3; ++method) {
            std::cout << names[method] << " median_total_us=" << median(totals[method])
                      << " median_setup_us=" << median(setups[method])
                      << " median_query_us=" << median(queryTimes[method])
                      << " mean_steps=" << steps[method] / repeats
                      << " relative_rmse=" << std::sqrt(sqError[method] / n)
                      << " rms_reported_rse=" << std::sqrt(sqSE[method] / n)
                      << " coverage95=" << coverage[method] << "/" << repeats * count << "\n";
        }
        for (int method = 1; method < 3; ++method) {
            double mean = 0.0, ss = 0.0;
            std::vector<double> diff;
            for (int rep = 0; rep < repeats; ++rep) {
                const double d = totals[0][rep] - totals[method][rep];
                diff.push_back(d); mean += d / repeats;
            }
            for (double d : diff) ss += (d - mean) * (d - mean);
            std::cout << names[method] << " paired_mean_saving_us=" << mean
                      << " sd=" << std::sqrt(ss / (repeats - 1)) << "\n";
        }
    }
}
