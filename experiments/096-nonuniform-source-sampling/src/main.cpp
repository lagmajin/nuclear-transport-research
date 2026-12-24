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


struct Moments {
    int n = 0;
    double mean = 0.0, m2 = 0.0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0.0; }
};

constexpr std::array<double, 3> prob = {0.2, 0.5, 0.3};
constexpr std::array<int, 3> xs = {2, 8, 12};

static int selectSource(double u, const std::array<double, 3>& p) {
    if (u < p[0]) return 0;
    if (u < p[0] + p[1]) return 1;
    return 2;
}

static std::array<int, 3> weightedCounts(int n) {
    std::array<int, 3> counts{};
    std::array<double, 3> remainder{};
    int left = n;
    for (int j = 0; j < 3; ++j) {
        const double v = n * prob[j];
        counts[j] = static_cast<int>(std::floor(v + 1e-10));
        remainder[j] = v - counts[j];
        left -= counts[j];
    }
    while (left-- > 0) {
        int best = 0;
        for (int j = 1; j < 3; ++j) if (remainder[j] > remainder[best]) best = j;
        ++counts[best]; remainder[best] = -1.0;
    }
    return counts;
}

// Integrate the systematic count distribution over its uniform offset.
static double systematicBetween(int n, const std::array<double, 3>& means, double truth) {
    std::vector<double> cuts = {0.0, 1.0};
    double cdf = 0.0;
    for (int j = 0; j < 2; ++j) {
        cdf += prob[j];
        const double v = n * cdf;
        const double frac = v - std::floor(v);
        if (frac > 1e-10 && frac < 1.0 - 1e-10) cuts.push_back(frac);
    }
    std::sort(cuts.begin(), cuts.end());
    double variance = 0.0;
    for (size_t k = 1; k < cuts.size(); ++k) {
        const double u = (cuts[k - 1] + cuts[k]) / 2.0;
        double conditionalMean = 0.0;
        for (int i = 0; i < n; ++i) conditionalMean += means[selectSource((u + i) / n, prob)] / n;
        const double d = conditionalMean - truth;
        variance += (cuts[k] - cuts[k - 1]) * d * d;
    }
    return variance;
}

int main() {
    constexpr int trials = 1000, pilotN = 200000;
    Model m;
    m.px = m.py = m.pz = true;
    const auto f = makeField(m, 26), ref = makeField(m, 500);
    std::vector<double> r(ref.size());
    residual(m, ref, r);
    double maxResidual = 0.0, truth = 0.0;
    for (double v : r) maxResidual = std::max(maxResidual, std::fabs(v));
    std::array<double, 3> mu{}, variance{};
    for (int j = 0; j < 3; ++j) {
        const int x = xs[j], idx = static_cast<int>(nodeIndex(m, x, 8, 8));
        mu[j] = ref[idx]; truth += prob[j] * mu[j];
        std::mt19937_64 rng(960000ULL + j);
        Stats st;
        for (int i = 0; i < pilotN; ++i) {
            const WalkOut w = runHistory(rng, m, f, f, f[idx], 0.0, 0.0, x, 8, 8);
            st.add(w.score, w.cost);
        }
        variance[j] = st.variance();
    }
    std::cout << std::setprecision(10) << "Exp096 weighted source sampling, trials=" << trials
              << " pilot_roots=" << 3 * pilotN << " truth=" << truth
              << " reference_residual=" << maxResidual << "\n";
    for (int j = 0; j < 3; ++j)
        std::cout << "x=" << xs[j] << " p=" << prob[j] << " reference=" << mu[j]
                  << " pilot_variance=" << variance[j] << "\n";
    const char* names[] = {"iid", "residual", "systematic", "weighted_strata"};
    for (int n : {11, 17, 25}) {
        const auto strata = weightedCounts(n);
        std::array<int, 3> floorCounts{};
        std::array<double, 3> residualP{};
        int remaining = n;
        for (int j = 0; j < 3; ++j) {
            floorCounts[j] = static_cast<int>(std::floor(n * prob[j] + 1e-10));
            remaining -= floorCounts[j];
        }
        for (int j = 0; j < 3; ++j) residualP[j] = (n * prob[j] - floorCounts[j]) / remaining;
        double within = 0.0, between = 0.0, residualMean = 0.0, residualSecond = 0.0, stratVar = 0.0;
        for (int j = 0; j < 3; ++j) {
            within += prob[j] * variance[j];
            between += prob[j] * (mu[j] - truth) * (mu[j] - truth);
            residualMean += residualP[j] * mu[j];
            residualSecond += residualP[j] * mu[j] * mu[j];
            stratVar += prob[j] * prob[j] * variance[j] / strata[j];
        }
        const double residualBetween = remaining * (residualSecond - residualMean * residualMean) / (n * n);
        const std::array<double, 4> predicted = {
            (within + between) / n, within / n + residualBetween,
            within / n + systematicBetween(n, mu, truth), stratVar
        };
        std::cout << "\nroots=" << n << " strata=" << strata[0] << "/" << strata[1] << "/" << strata[2]
                  << " residual_fixed=" << floorCounts[0] << "/" << floorCounts[1] << "/" << floorCounts[2] << "\n";
        for (int method = 0; method < 4; ++method) {
            Moments errors, squares, costs;
            int covered = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(960000000ULL + n * 100000ULL + method * 10000ULL + trial);
                std::uniform_real_distribution<double> u(0.0, 1.0);
                std::array<int, 3> counts{};
                if (method == 0) {
                    for (int i = 0; i < n; ++i) ++counts[selectSource(u(rng), prob)];
                } else if (method == 1) {
                    counts = floorCounts;
                    for (int i = 0; i < remaining; ++i) ++counts[selectSource(u(rng), residualP)];
                } else if (method == 2) {
                    const double offset = u(rng);
                    for (int i = 0; i < n; ++i) ++counts[selectSource((offset + i) / n, prob)];
                } else counts = strata;
                double estimate = 0.0, cost = 0.0;
                for (int j = 0; j < 3; ++j) {
                    const int idx = static_cast<int>(nodeIndex(m, xs[j], 8, 8));
                    double sum = 0.0;
                    for (int i = 0; i < counts[j]; ++i) {
                        const WalkOut w = runHistory(rng, m, f, f, f[idx], 0.0, 0.0, xs[j], 8, 8);
                        sum += w.score; cost += static_cast<double>(w.cost);
                    }
                    if (method == 3) estimate += prob[j] * sum / counts[j];
                    else estimate += sum / n;
                }
                const double error = estimate - truth;
                errors.add(error); squares.add(error * error); costs.add(cost);
                covered += std::fabs(error) <= 1.96 * std::sqrt(predicted[method]);
                std::cout << "trial=" << trial << " method=" << names[method] << " estimate=" << estimate
                          << " steps=" << cost << " counts=" << counts[0] << "/" << counts[1] << "/" << counts[2] << "\n";
            }
            const double p = static_cast<double>(covered) / trials, z2 = 1.96 * 1.96;
            const double center = (p + z2 / (2.0 * trials)) / (1.0 + z2 / trials);
            const double half = 1.96 * std::sqrt(p * (1.0 - p) / trials + z2 / (4.0 * trials * trials))
                                / (1.0 + z2 / trials);
            std::cout << "summary n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " bias_se=" << std::sqrt(errors.variance() / trials)
                      << " rmse=" << std::sqrt(squares.mean) << " empirical_variance=" << errors.variance()
                      << " predicted_variance=" << predicted[method] << " mean_steps=" << costs.mean
                      << " coverage=" << covered << "/" << trials << " wilson95=["
                      << center - half << "," << center + half << "]\n";
        }
    }
}
