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
#include <stdexcept>

struct Stats {
    long long n = 0;
    double mean = 0, m2 = 0, cost = 0;
    void add(double v, double steps = 0) {
        ++n;
        const double d = v - mean;
        mean += d / static_cast<double>(n);
        m2 += d * (v - mean);
        cost += steps;
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0; }
};

static std::uint64_t mixSeed(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static Stats sample(std::mt19937_64& rng, const Model& m,
                    const std::vector<double>& f, int x, int n) {
    Stats s;
    const double wRef = f[nodeIndex(m, x, 8, 8)];
    for (int i = 0; i < n; ++i) {
        const auto w = runHistory(rng, m, f, f, wRef, 0.0, 0.0, x, 8, 8);
        s.add(w.score, static_cast<double>(w.cost));
    }
    return s;
}

static std::array<int, 3> allocate(const std::array<Stats, 3>& pilot, int budget) {
    std::array<double, 3> sd{}, fraction{};
    double total = 0;
    for (int j = 0; j < 3; ++j) total += sd[j] = std::sqrt(std::max(0.0, pilot[j].variance()));
    if (!(total > 0)) return {budget / 3, budget / 3, budget - 2 * (budget / 3)};
    std::array<int, 3> q{};
    int used = 0;
    for (int j = 0; j < 3; ++j) {
        const double target = (budget - 6) * sd[j] / total;
        q[j] = 2 + static_cast<int>(std::floor(target));
        fraction[j] = target - std::floor(target);
        used += q[j];
    }
    while (used < budget) {
        const int j = static_cast<int>(std::max_element(fraction.begin(), fraction.end()) - fraction.begin());
        ++q[j]; ++used; fraction[j] = -1;
    }
    return q;
}

int main() {
    constexpr int trials = 200, budget = 12000;
    constexpr std::array<int, 3> xs = {2, 8, 12};
    Model m;
    m.px = m.py = m.pz = true;
    std::vector<double> f(m.size(), 0), ref(m.size(), 0), work(m.size());
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, ref, work);
    residual(m, ref, work);
    double residualMax = 0, truth = 0;
    for (double v : work) residualMax = std::max(residualMax, std::fabs(v));
    for (int x : xs) truth += ref[nodeIndex(m, x, 8, 8)] / 3;
    std::ofstream raw("experiments/085-pilot-allocation-sensitivity/results/exp085-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "method,pilot_per_stratum,trial,n2,n8,n12,estimate,conditional_variance,pilot_steps,main_steps,covered\n";
    std::cout << std::setprecision(6) << "Exp085 repeated independent pilot allocation\n"
              << "truth=" << truth << " residual=" << residualMax
              << " trials=" << trials << " main_budget=" << budget << "\n";
    double baseline = 0;
    for (int p : {0, 30, 300, 3000, 30000}) {
        Stats errors, squaredErrors, costs, variances, pilotCosts;
        std::array<Stats, 3> quotas;
        int covered = 0;
        for (int t = 0; t < trials; ++t) {
            const std::uint64_t base = 850000000ULL + static_cast<std::uint64_t>(p) * 100000ULL + t * 10ULL;
            std::array<int, 3> q = {budget / 3, budget / 3, budget / 3};
            double pcost = 0;
            if (p) {
                std::mt19937_64 pilotRng(mixSeed(base));
                std::array<Stats, 3> pilot;
                for (int j = 0; j < 3; ++j) {
                    pilot[j] = sample(pilotRng, m, f, xs[j], p);
                    pcost += pilot[j].cost;
                }
                q = allocate(pilot, budget);
            }
            std::mt19937_64 mainRng(mixSeed(base + 1));
            double estimate = 0, variance = 0, cost = 0;
            for (int j = 0; j < 3; ++j) {
                const Stats s = sample(mainRng, m, f, xs[j], q[j]);
                estimate += s.mean / 3;
                variance += s.variance() / (9 * q[j]);
                cost += s.cost;
                quotas[j].add(q[j]);
            }
            const double err = estimate - truth;
            const int hit = std::fabs(err) <= 1.96 * std::sqrt(variance);
            covered += hit;
            errors.add(err); squaredErrors.add(err * err);
            costs.add(cost + pcost); pilotCosts.add(pcost); variances.add(variance);
            raw << (p ? "neyman" : "equal") << ',' << p << ',' << t << ','
                << q[0] << ',' << q[1] << ',' << q[2] << ',' << estimate << ','
                << variance << ',' << pcost << ',' << cost << ',' << hit << '\n';
        }
        const double mse = squaredErrors.mean;
        const double efficiency = mse * costs.mean;
        if (!p) baseline = efficiency;
        const double c = static_cast<double>(covered) / trials, z = 1.96, zz = z * z;
        const double center = (c + zz / (2 * trials)) / (1 + zz / trials);
        const double half = z * std::sqrt(c * (1 - c) / trials + zz / (4 * trials * trials)) / (1 + zz / trials);
        std::cout << "\npilot_per_stratum=" << p
                  << " bias=" << errors.mean << " rmse=" << std::sqrt(mse)
                  << " mean_conditional_variance=" << variances.mean
                  << " mse_over_mean_variance=" << mse / variances.mean
                  << " coverage=" << covered << "/" << trials
                  << " Wilson95=[" << center - half << "," << center + half << "]\n"
                  << "mean_total_steps=" << costs.mean << " mean_pilot_steps=" << pilotCosts.mean
                  << " mse_times_steps=" << efficiency << " gain_vs_equal=" << baseline / efficiency
                  << " empirical_mse_se=" << std::sqrt(squaredErrors.variance() / trials) << "\n";
        for (int j = 0; j < 3; ++j)
            std::cout << "x=" << xs[j] << " quota_mean=" << quotas[j].mean
                      << " quota_sd=" << std::sqrt(quotas[j].variance()) << "\n";
    }
}
