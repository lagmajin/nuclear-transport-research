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

struct Group {
    int n = 0;
    double mean = 0.0, m2 = 0.0;
    long long steps = 0;
    void add(double y, long long c) {
        ++n;
        const double d = y - mean;
        mean += d / n;
        m2 += d * (y - mean);
        steps += c;
    }
    void merge(const Group& b) {
        if (!b.n) return;
        if (!n) { *this = b; return; }
        const double d = b.mean - mean;
        const int total = n + b.n;
        m2 += b.m2 + d * d * n * b.n / total;
        mean += d * b.n / total;
        n = total;
        steps += b.steps;
    }
};
using Groups = std::array<Group, 3>;
constexpr std::array<int, 3> XS = {2, 8, 12};
using Values = std::array<double, 3>;

static Groups draw(const Model& m, const std::vector<double>& proposal,
                   const Values& weights, int n, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::discrete_distribution<int> source(weights.begin(), weights.end());
    Groups g{};
    for (int i = 0; i < n; ++i) {
        const int j = source(rng), x = XS[j];
        const auto idx = nodeIndex(m, x, m.gy / 2, m.gz / 2);
        const WalkOut w = runHistory(rng, m, proposal, proposal, proposal[idx],
                                     0.0, 0.0, x, m.gy / 2, m.gz / 2);
        g[j].add(w.score, w.cost);
    }
    return g;
}

static double controlMean(const Values& w, const Values& f) {
    double s = 0.0;
    for (size_t j = 0; j < w.size(); ++j) s += w[j] * f[j];
    return s;
}

static double fit(const Groups& g, const Values& f) {
    double n = 0.0, my = 0.0, mf = 0.0;
    for (size_t j = 0; j < g.size(); ++j) {
        n += g[j].n;
        my += g[j].n * g[j].mean;
        mf += g[j].n * f[j];
    }
    my /= n; mf /= n;
    double cov = 0.0, var = 0.0;
    for (size_t j = 0; j < g.size(); ++j) {
        cov += g[j].n * (g[j].mean - my) * (f[j] - mf);
        var += g[j].n * (f[j] - mf) * (f[j] - mf);
    }
    return var > 1e-30 ? cov / var : 0.0;
}

struct Estimate {
    double value = 0.0, se = 0.0;
    long long steps = 0;
};

static Estimate estimate(const Groups& g, const Values& weights, const Values& f, double b) {
    const double mf = controlMean(weights, f);
    double n = 0.0, mean = 0.0, m2 = 0.0;
    long long steps = 0;
    for (size_t j = 0; j < g.size(); ++j) {
        if (!g[j].n) continue;
        const double v = g[j].mean - b * (f[j] - mf);
        const double d = v - mean, next = n + g[j].n;
        m2 += g[j].m2 + d * d * n * g[j].n / next;
        mean += d * g[j].n / next;
        n = next;
        steps += g[j].steps;
    }
    return {mean, std::sqrt(std::max(0.0, m2 / (n - 1) / n)), steps};
}

struct Summary {
    double error = 0.0, error2 = 0.0, se = 0.0, steps = 0.0, b = 0.0, b2 = 0.0;
    int cover = 0;
    void add(double e, const Estimate& est, double beta, long long cost) {
        error += e; error2 += e * e; se += est.se; steps += static_cast<double>(cost);
        b += beta; b2 += beta * beta;
        cover += std::fabs(e) <= 1.96 * est.se;
    }
};

int main() {
    constexpr int trials = 200, pilotN = 3000, holdoutN = 6000, extraN = 3000;
    constexpr std::array<int, 4> iterations = {2, 6, 12, 26};
    const std::array<Values, 4> weights = {{{1.0/3, 1.0/3, 1.0/3},
        {0.8, 0.15, 0.05}, {0.05, 0.15, 0.8}, {0.1, 0.8, 0.1}}};
    constexpr const char* methods[] = {"none", "one", "fitted"};
    Model m;
    m.px = m.py = m.pz = true;
    const auto setupStart = std::chrono::steady_clock::now();
    std::array<Values, 4> guides{};
    std::vector<double> field(static_cast<size_t>(m.size()), 0.0), work(field.size());
    for (int k = 1; k <= 26; ++k) {
        jacobiStep(m, field, work);
        for (size_t t = 0; t < iterations.size(); ++t) if (k == iterations[t])
            for (size_t j = 0; j < XS.size(); ++j)
                guides[t][j] = field[nodeIndex(m, XS[j], m.gy / 2, m.gz / 2)];
    }
    const double setupUs = std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - setupStart).count();
    const auto ref = makeField(m, 500);
    Values truth{};
    for (size_t j = 0; j < XS.size(); ++j)
        truth[j] = ref[nodeIndex(m, XS[j], m.gy / 2, m.gz / 2)];
    std::ofstream raw("experiments/091-control-robustness/results/exp091-control-robustness.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "weight_case,iterations,trial,method,beta,truth,estimate,se,error,steps\n";
    std::cout << std::setprecision(9) << "Exp091 source control robustness\n"
              << "trials=" << trials << " pilot=" << pilotN << " holdout=" << holdoutN
              << " matched_total_roots=" << holdoutN + extraN << " setup_us=" << setupUs << "\n";
    for (size_t w = 0; w < weights.size(); ++w) {
        const double target = controlMean(weights[w], truth);
        std::array<std::array<Summary, 3>, 4> sum{};
        double pilotSteps = 0.0;
        const auto sampleStart = std::chrono::steady_clock::now();
        for (int trial = 0; trial < trials; ++trial) {
            const std::uint64_t seed = 910000000ULL + w * 100000ULL + trial * 10ULL;
            const Groups pilot = draw(m, field, weights[w], pilotN, seed);
            Groups hold = draw(m, field, weights[w], holdoutN, seed + 1);
            Groups full = hold;
            const Groups extra = draw(m, field, weights[w], extraN, seed + 2);
            long long psteps = 0;
            for (size_t j = 0; j < XS.size(); ++j) {
                full[j].merge(extra[j]);
                psteps += pilot[j].steps;
            }
            pilotSteps += static_cast<double>(psteps);
            for (size_t k = 0; k < guides.size(); ++k) {
                const double b = fit(pilot, guides[k]);
                for (int method = 0; method < 3; ++method) {
                    const double beta = method == 0 ? 0.0 : method == 1 ? 1.0 : b;
                    const Estimate est = estimate(method == 2 ? hold : full, weights[w], guides[k], beta);
                    const long long cost = est.steps + (method == 2 ? psteps : 0);
                    const double error = est.value - target;
                    sum[k][method].add(error, est, beta, cost);
                    raw << w << ',' << iterations[k] << ',' << trial << ',' << methods[method] << ','
                        << beta << ',' << target << ',' << est.value << ',' << est.se << ','
                        << error << ',' << cost << '\n';
                }
            }
        }
        const double ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - sampleStart).count();
        std::cout << "\nweight_case=" << w << " truth=" << target
                  << " mean_pilot_steps=" << pilotSteps / trials << " shared_run_ms=" << ms << "\n";
        for (size_t k = 0; k < guides.size(); ++k) {
            const double mf = controlMean(weights[w], guides[k]);
            double vf = 0.0, cov = 0.0;
            for (size_t j = 0; j < XS.size(); ++j) {
                vf += weights[w][j] * (guides[k][j] - mf) * (guides[k][j] - mf);
                cov += weights[w][j] * (truth[j] - target) * (guides[k][j] - mf);
            }
            std::cout << "iterations=" << iterations[k] << " oracle_beta=" << (vf > 1e-30 ? cov / vf : 0.0) << "\n";
            for (int method = 0; method < 3; ++method) {
                const Summary& a = sum[k][method];
                const double bmean = a.b / trials;
                std::cout << methods[method] << " bias=" << a.error / trials
                          << " rmse=" << std::sqrt(a.error2 / trials)
                          << " mean_se=" << a.se / trials << " coverage=" << a.cover << "/" << trials
                          << " beta_mean=" << bmean
                          << " beta_sd=" << std::sqrt(std::max(0.0, (a.b2 - trials * bmean * bmean) / (trials - 1)))
                          << " mean_steps=" << a.steps / trials << "\n";
            }
        }
    }
}
