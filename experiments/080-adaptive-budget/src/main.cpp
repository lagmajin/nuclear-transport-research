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
    long long steps = 0;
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
        st.steps += w.cost;
    }
    return st;
}

#include <fstream>
#include <numeric>

struct Outcome {
    double error = 0.0, se = 0.0, z = 0.0;
    long long steps = 0;
};

static Outcome outcome(const Stats& s, double truth) {
    const double e = (s.mean - truth) / truth;
    const double se = s.se() / truth;
    return {e, se, se > 0.0 ? e / se : 0.0, s.steps};
}

static void row(std::ofstream& raw, int rep, const char* method, const char* phase,
                int x, const Stats& s, double truth) {
    const Outcome o = outcome(s, truth);
    raw << rep << ',' << method << ',' << phase << ',' << x << ',' << s.n << ','
        << s.steps << ',' << o.error << ',' << o.se << ',' << o.z << '\n';
}

struct Totals {
    double sumError = 0.0, sumError2 = 0.0, sumSE = 0.0, maxZ = 0.0;
    int coverage = 0;
    void add(const Outcome& o) {
        sumError += o.error;
        sumError2 += o.error * o.error;
        sumSE += o.se;
        maxZ = std::max(maxZ, std::fabs(o.z));
        if (std::fabs(o.error) <= 1.96 * o.se) ++coverage;
    }
};

static void support(const Model& m, const std::vector<double>& f) {
    double minQ = 1.0, maxQ = 0.0;
    int failures = 0;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                double imp[6], sum = 0.0;
                int status[6];
                for (int d = 0; d < m.dirs; ++d) {
                    long long dst = 0;
                    status[d] = stepResolve(m, x, y, z, d, dst);
                    imp[d] = status[d] == 1 ? f[dst] : status[d] == 0 ? 1.0 : 0.0;
                    sum += imp[d];
                }
                for (int d = 0; d < m.dirs; ++d) if (status[d] >= 0) {
                    const double q = sum > 0.0 ? imp[d] / sum : 1.0 / m.dirs;
                    if (!(q > 0.0)) ++failures;
                    else { minQ = std::min(minQ, q); maxQ = std::max(maxQ, q); }
                }
            }
    std::cout << "support_failures=" << failures << " min_q=" << minQ
              << " max_q=" << maxQ << "\n";
}

int main() {
    constexpr int reps = 60, pilotN = 2000, fixedN = 20000;
    constexpr std::array<int, 3> xs = {4, 8, 12};
    Model m;
    m.px = m.py = m.pz = true;
    const auto reference = makeField(m, 500);
    const auto f = makeField(m, 26);
    std::ofstream raw("experiments/080-adaptive-budget/results/exp080-adaptive-budget.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "rep,method,phase,x,histories,steps,relative_error,relative_se,z\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "Exp080 adaptive allocation under estimated step budget\n";
    std::cout << "16^3 periodic, 60 repetitions, fixed 20000/source, pilot 2000/source\n";
    support(m, f);
    for (bool window : {false, true}) {
        const char* method = window ? "window" : "off";
        std::array<Totals, 3> fixedStats{}, adaptiveStats{};
        std::vector<double> lossDiff;
        long long fixedSteps = 0, adaptiveSteps = 0;
        double fixedUs = 0.0, adaptiveUs = 0.0;
        double allocated = 0.0;
        for (int rep = 0; rep < reps; ++rep) {
            std::array<Stats, 3> pilot{};
            std::array<double, 3> cost{}, variance{}, weight{};
            double budget = 0.0, spent = 0.0, denom = 0.0;
            const std::uint64_t base = 800000000ULL + static_cast<std::uint64_t>(window) * 10000000ULL
                                      + static_cast<std::uint64_t>(rep) * 10000ULL;
            auto t = std::chrono::steady_clock::now();
            for (size_t j = 0; j < xs.size(); ++j) {
                const int x = xs[j];
                pilot[j] = sample(m, f, x, window, pilotN, base + j);
                cost[j] = static_cast<double>(pilot[j].steps) / pilotN;
                const double scale = std::max(1e-15, std::fabs(pilot[j].mean));
                variance[j] = std::max(1e-12, pilot[j].variance() / (scale * scale));
                budget += fixedN * cost[j];
                spent += static_cast<double>(pilot[j].steps);
                weight[j] = std::sqrt(variance[j] / cost[j]);
                denom += std::sqrt(variance[j] * cost[j]);
            }
            double adaptiveElapsed = elapsedUs(t);
            adaptiveSteps += static_cast<long long>(spent);
            double fixedLoss = 0.0, adaptiveLoss = 0.0;
            for (size_t j = 0; j < xs.size(); ++j) {
                const int x = xs[j];
                const int idx = static_cast<int>(nodeIndex(m, x, m.gy / 2, m.gz / 2));
                const double truth = reference[idx];
                const int n = std::max(2, static_cast<int>(std::floor(
                    std::max(0.0, budget - spent) * weight[j] / denom)));
                row(raw, rep, method, "pilot", x, pilot[j], truth);
                t = std::chrono::steady_clock::now();
                const Stats fix = sample(m, f, x, window, fixedN, base + 100 + j);
                fixedUs += elapsedUs(t);
                t = std::chrono::steady_clock::now();
                const Stats ada = sample(m, f, x, window, n, base + 200 + j);
                adaptiveElapsed += elapsedUs(t);
                const Outcome fo = outcome(fix, truth), ao = outcome(ada, truth);
                fixedStats[j].add(fo);
                adaptiveStats[j].add(ao);
                fixedSteps += fo.steps;
                adaptiveSteps += ao.steps;
                allocated += n;
                fixedLoss += fo.error * fo.error / xs.size();
                adaptiveLoss += ao.error * ao.error / xs.size();
                row(raw, rep, method, "fixed", x, fix, truth);
                row(raw, rep, method, "adaptive", x, ada, truth);
            }
            adaptiveUs += adaptiveElapsed;
            lossDiff.push_back(fixedLoss - adaptiveLoss);
        }
        const double meanDiff = std::accumulate(lossDiff.begin(), lossDiff.end(), 0.0) / reps;
        double ss = 0.0;
        for (double v : lossDiff) ss += (v - meanDiff) * (v - meanDiff);
        const double diffSE = std::sqrt(ss / (reps - 1) / reps);
        std::cout << "\nmethod=" << method << " fixed_steps=" << fixedSteps
                  << " adaptive_steps_with_pilot=" << adaptiveSteps
                  << " step_ratio=" << static_cast<double>(adaptiveSteps) / fixedSteps
                  << " fixed_ms=" << fixedUs / 1000.0 << " adaptive_ms=" << adaptiveUs / 1000.0
                  << " mean_production_histories_per_source=" << allocated / (reps * xs.size()) << "\n";
        std::cout << std::setprecision(9) << "mean_loss_difference_fixed_minus_adaptive=" << meanDiff
                  << " approx95_halfwidth=" << 1.96 * diffSE << "\n" << std::setprecision(6);
        for (size_t j = 0; j < xs.size(); ++j) {
            const auto print = [&](const char* policy, const Totals& a) {
                std::cout << "x=" << xs[j] << " " << policy
                          << " rel_bias=" << a.sumError / reps
                          << " rel_RMSE=" << std::sqrt(a.sumError2 / reps)
                          << " mean_rel_SE=" << a.sumSE / reps
                          << " coverage95=" << a.coverage << "/" << reps
                          << " max_abs_z=" << a.maxZ << "\n";
            };
            print("fixed", fixedStats[j]);
            print("adaptive", adaptiveStats[j]);
        }
    }
}
