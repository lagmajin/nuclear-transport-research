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
template<class Rng>
static WalkOut runHistory(Rng& rng, const Model& m,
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



struct Moments {
    long long n = 0;
    double mean = 0.0, m2 = 0.0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / static_cast<double>(n);
        m2 += d * (x - mean);
    }
    double variance() const { return n > 1 ? m2 / static_cast<double>(n - 1) : 0.0; }
};

// Complement each engine output. uniform_real_distribution maps this to
// approximately 1-U at floating-point precision.
struct Mirror {
    using result_type = std::mt19937_64::result_type;
    std::mt19937_64 engine;
    explicit Mirror(std::uint64_t seed) : engine(seed) {}
    static constexpr result_type min() { return std::mt19937_64::min(); }
    static constexpr result_type max() { return std::mt19937_64::max(); }
    result_type operator()() { return max() - engine(); }
};

static std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Pairs {
    Moments first, second, average, steps;
    double cross = 0.0;
    void add(const WalkOut& a, const WalkOut& b) {
        const double delta = a.score - first.mean;
        first.add(a.score);
        second.add(b.score);
        cross += delta * (b.score - second.mean);
        average.add((a.score + b.score) / 2.0);
        steps.add(static_cast<double>(a.cost + b.cost));
    }
    double covariance() const { return cross / static_cast<double>(first.n - 1); }
};

int main() {
    constexpr int trials = 100, pairs = 1000;
    Model m;
    m.px = m.py = m.pz = true;
    std::vector<double> f(m.size(), 0.0), work(m.size()), reference(m.size(), 0.0);
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, reference, work);
    residual(m, reference, work);
    double maxResidual = 0.0;
    for (double r : work) maxResidual = std::max(maxResidual, std::fabs(r));
    std::cout << std::setprecision(10) << "Exp094 antithetic pairs, trials=" << trials
              << " pairs_per_trial=" << pairs << " reference_residual=" << maxResidual << "\n";
    for (int x : {4, 8, 12}) {
        const double truth = reference[nodeIndex(m, x, 8, 8)];
        std::array<Moments, 2> pairVar, pairCov, stepCost, efficiency, errors;
        Moments diff, ratioInfluence;
        std::array<std::vector<double>, 2> effValues;
        std::cout << "x=" << x << " truth=" << truth << "\n";
        for (int t = 0; t < trials; ++t) {
            std::array<Pairs, 2> stats;
            for (int p = 0; p < pairs; ++p) {
                const std::uint64_t key = (static_cast<std::uint64_t>(x) * trials + t) * pairs + p;
                const std::uint64_t seed = mix(940000000ULL + key * 2);
                const std::uint64_t other = mix(940000000ULL + key * 2 + 1);
                std::mt19937_64 first(seed), independent(other);
                Mirror mirrored(seed);
                const double wRef = f[nodeIndex(m, x, 8, 8)];
                const WalkOut a = runHistory(first, m, f, f, wRef, 0.0, 0.0, x, 8, 8);
                const WalkOut b = runHistory(independent, m, f, f, wRef, 0.0, 0.0, x, 8, 8);
                const WalkOut c = runHistory(mirrored, m, f, f, wRef, 0.0, 0.0, x, 8, 8);
                stats[0].add(a, b);
                stats[1].add(a, c);
            }
            for (int method = 0; method < 2; ++method) {
                const Pairs& s = stats[method];
                const double var = s.average.variance();
                const double cov = s.covariance();
                const double identity = (s.first.variance() + s.second.variance() + 2.0 * cov) / 4.0;
                if (std::fabs(var - identity) > 1e-10 * std::max(1e-30, var)) return 1;
                pairVar[method].add(var);
                pairCov[method].add(cov);
                stepCost[method].add(s.steps.mean);
                const double eff = var * s.steps.mean;
                efficiency[method].add(eff);
                effValues[method].push_back(eff);
                errors[method].add((s.average.mean - truth) / truth);
                std::cout << "trial=" << t << " method=" << (method ? "antithetic" : "independent")
                          << " mean=" << s.average.mean << " pair_variance=" << var
                          << " covariance=" << cov << " steps_per_pair=" << s.steps.mean << "\n";
            }
        }
        const double ratio = efficiency[1].mean / efficiency[0].mean;
        for (int t = 0; t < trials; ++t) {
            diff.add(effValues[1][t] - effValues[0][t]);
            ratioInfluence.add(effValues[1][t] - ratio * effValues[0][t]);
        }
        for (int method = 0; method < 2; ++method) {
            std::cout << "summary x=" << x << " method=" << (method ? "antithetic" : "independent")
                      << " pair_variance=" << pairVar[method].mean << " covariance=" << pairCov[method].mean
                      << " steps_per_pair=" << stepCost[method].mean
                      << " variance_times_steps=" << efficiency[method].mean
                      << " relative_bias=" << errors[method].mean
                      << " bias_se=" << std::sqrt(errors[method].variance() / trials) << "\n";
        }
        std::cout << "efficiency_ratio anti/independent=" << ratio
                  << " paired_delta_se=" << std::sqrt(ratioInfluence.variance() / trials) / efficiency[0].mean
                  << " paired_difference_se=" << std::sqrt(diff.variance() / trials) << "\n";
    }
}
