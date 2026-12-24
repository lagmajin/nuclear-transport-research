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


struct Stats {
    long long n = 0;
    double mean = 0.0, m2 = 0.0, cost = 0.0;
    void add(const WalkOut& w) {
        ++n;
        const double d = w.score - mean;
        mean += d / static_cast<double>(n);
        m2 += d * (w.score - mean);
        cost += static_cast<double>(w.cost);
    }
    double variance() const { return n > 1 ? m2 / static_cast<double>(n - 1) : 0.0; }
};


struct Method {
    const char* name;
    std::array<int, 3> n;
};

int main() {
    constexpr int pilotN = 200000, trials = 60, basePerStratum = 4000;
    const std::array<int, 3> xs = {2, 8, 12};
    constexpr int y = 8, z = 8;
    Model m;
    m.px = m.py = m.pz = true;
    std::vector<double> f(m.size(), 0.0), work(m.size()), ref(m.size(), 0.0);
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, ref, work);
    residual(m, ref, work);
    double truth = 0.0, residualMax = 0.0;
    for (double r : work) residualMax = std::max(residualMax, std::fabs(r));
    std::array<double, 3> sd{}, cost{};
    double pilotSteps = 0.0;
    for (int j = 0; j < 3; ++j) {
        const int x = xs[j];
        truth += ref[nodeIndex(m, x, y, z)] / 3.0;
        std::mt19937_64 rng(840000ULL + j);
        Stats st;
        for (int i = 0; i < pilotN; ++i)
            st.add(runHistory(rng, m, f, f, f[nodeIndex(m, x, y, z)], 0.0, 0.0, x, y, z));
        sd[j] = std::sqrt(st.variance());
        cost[j] = st.cost / pilotN;
        pilotSteps += st.cost;
    }
    double target = 0.0, sumSd = 0.0, sdCost = 0.0, sdSqrtCost = 0.0;
    for (int j = 0; j < 3; ++j) {
        target += basePerStratum * cost[j];
        sumSd += sd[j];
        sdCost += sd[j] * cost[j];
        sdSqrtCost += sd[j] * std::sqrt(cost[j]);
    }
    if (!(sumSd > 0.0 && sdCost > 0.0 && sdSqrtCost > 0.0)) return 1;
    Method equal{"equal", {basePerStratum, basePerStratum, basePerStratum}};
    Method fixed{"neyman_fixed_roots", {}}, matched{"neyman_matched_steps", {}}, aware{"cost_aware", {}};
    for (int j = 0; j < 3; ++j) {
        fixed.n[j] = std::max(2, static_cast<int>(std::floor(3 * basePerStratum * sd[j] / sumSd)));
        matched.n[j] = std::max(2, static_cast<int>(std::floor(target * sd[j] / sdCost)));
        aware.n[j] = std::max(2, static_cast<int>(std::floor(target * sd[j] / std::sqrt(cost[j]) / sdSqrtCost)));
    }
    fixed.n[2] = 3 * basePerStratum - fixed.n[0] - fixed.n[1];
    if (fixed.n[2] < 2) return 1;
    std::cout << std::setprecision(10) << "Exp084 cost aware stratification\n"
              << "truth=" << truth << " reference_max_residual=" << residualMax
              << " target_expected_steps=" << target << " trials=" << trials << "\n"
              << "pilot_roots=" << 3 * pilotN << " pilot_steps=" << pilotSteps << "\n";
    for (int j = 0; j < 3; ++j)
        std::cout << "x=" << xs[j] << " pilot_sd=" << sd[j] << " steps_per_root=" << cost[j] << "\n";
    const std::array<Method, 4> methods = {equal, fixed, matched, aware};
    for (int k = 0; k < 4; ++k) {
        const auto& method = methods[k];
        double expected = 0.0, predictedVar = 0.0;
        for (int j = 0; j < 3; ++j) {
            expected += method.n[j] * cost[j];
            predictedVar += sd[j] * sd[j] / (9.0 * method.n[j]);
        }
        Stats errors, sqErrors;
        double actualCost = 0.0, estimatedVar = 0.0;
        int covered = 0;
        std::cout << "\nmethod=" << method.name << " n=" << method.n[0] << "/" << method.n[1]
                  << "/" << method.n[2] << " expected_steps=" << expected
                  << " pilot_predicted_variance=" << predictedVar << "\n";
        for (int t = 0; t < trials; ++t) {
            std::mt19937_64 rng(84000000ULL + 1000ULL * k + t);
            double value = 0.0, variance = 0.0, steps = 0.0;
            for (int j = 0; j < 3; ++j) {
                Stats st;
                const int x = xs[j];
                for (int i = 0; i < method.n[j]; ++i)
                    st.add(runHistory(rng, m, f, f, f[nodeIndex(m, x, y, z)], 0.0, 0.0, x, y, z));
                value += st.mean / 3.0;
                variance += st.variance() / (9.0 * st.n);
                steps += st.cost;
            }
            const double error = value - truth;
            errors.add({error, 0});
            sqErrors.add({error * error, 0});
            estimatedVar += variance;
            actualCost += steps;
            covered += std::fabs(error) <= 1.96 * std::sqrt(variance);
            std::cout << "trial=" << t << " value=" << value << " variance=" << variance
                      << " steps=" << steps << "\n";
        }
        const double mseSe = std::sqrt(sqErrors.variance() / trials);
        const double lo = std::sqrt(std::max(0.0, sqErrors.mean - 1.96 * mseSe));
        const double hi = std::sqrt(sqErrors.mean + 1.96 * mseSe);
        std::cout << "summary " << method.name << " bias=" << errors.mean
                  << " rmse=" << std::sqrt(sqErrors.mean) << " rmse_approx95=[" << lo << "," << hi << "]"
                  << " mean_estimated_variance=" << estimatedVar / trials
                  << " mean_steps=" << actualCost / trials << " coverage95=" << covered << "/" << trials << "\n";
    }
}
