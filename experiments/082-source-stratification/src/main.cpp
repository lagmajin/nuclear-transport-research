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

struct Estimate {
    double value = 0.0, variance = 0.0, cost = 0.0;
};

int main() {
    Model m;
    m.px = m.py = m.pz = true;
    const std::array<int, 3> xs = {2, 8, 12};
    const int y = 8, z = 8, nTrials = 200, budget = 12000, pilotN = 200000;
    std::vector<double> f(m.size(), 0.0), work(m.size()), ref(m.size(), 0.0);
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, ref, work);
    residual(m, ref, work);
    double maxResidual = 0.0, truth = 0.0;
    for (double r : work) maxResidual = std::max(maxResidual, std::fabs(r));
    for (int x : xs) truth += ref[nodeIndex(m, x, y, z)] / 3.0;
    std::mt19937_64 pilotRng(812345ULL);
    std::array<Stats, 3> pilot;
    for (int j = 0; j < 3; ++j) {
        const int x = xs[j];
        for (int i = 0; i < pilotN; ++i)
            pilot[j].add(runHistory(pilotRng, m, f, f, f[nodeIndex(m, x, y, z)],
                                    0.0, 0.0, x, y, z));
    }
    std::array<int, 3> quota{};
    double sumSd = 0.0;
    for (const auto& p : pilot) sumSd += std::sqrt(p.variance());
    quota[0] = std::max(2, static_cast<int>(budget * std::sqrt(pilot[0].variance()) / sumSd));
    quota[1] = std::max(2, static_cast<int>(budget * std::sqrt(pilot[1].variance()) / sumSd));
    quota[2] = budget - quota[0] - quota[1];
    if (quota[2] < 2) return 1;
    std::cout << std::setprecision(9) << "Exp082 source stratification\n"
              << "truth=" << truth << " reference_max_residual=" << maxResidual
              << " budget=" << budget << " trials=" << nTrials << "\n";
    for (int j = 0; j < 3; ++j)
        std::cout << "x=" << xs[j] << " reference=" << ref[nodeIndex(m, xs[j], y, z)]
                  << " pilot_variance=" << pilot[j].variance()
                  << " pilot_steps_per_root=" << pilot[j].cost / pilotN
                  << " quota=" << quota[j] << "\n";
    std::cout << "pilot_roots=" << 3 * pilotN << " pilot_steps="
              << pilot[0].cost + pilot[1].cost + pilot[2].cost << "\n";
    const char* names[] = {"random", "equal", "neyman"};
    for (int method = 0; method < 3; ++method) {
        Stats errors;
        double sumVar = 0.0, totalCost = 0.0;
        int covered = 0;
        for (int trial = 0; trial < nTrials; ++trial) {
            std::mt19937_64 rng(900000ULL + 1000ULL * method + trial);
            std::uniform_int_distribution<int> source(0, 2);
            Estimate e;
            if (method == 0) {
                Stats all;
                for (int i = 0; i < budget; ++i) {
                    const int x = xs[source(rng)];
                    all.add(runHistory(rng, m, f, f, f[nodeIndex(m, x, y, z)],
                                       0.0, 0.0, x, y, z));
                }
                e = {all.mean, all.variance() / all.n, all.cost};
            } else {
                for (int j = 0; j < 3; ++j) {
                    Stats group;
                    const int count = method == 1 ? budget / 3 : quota[j];
                    const int x = xs[j];
                    for (int i = 0; i < count; ++i)
                        group.add(runHistory(rng, m, f, f, f[nodeIndex(m, x, y, z)],
                                             0.0, 0.0, x, y, z));
                    e.value += group.mean / 3.0;
                    e.variance += group.variance() / (9.0 * group.n);
                    e.cost += group.cost;
                }
            }
            const double error = e.value - truth;
            errors.add({error, 0});
            sumVar += e.variance;
            totalCost += e.cost;
            covered += std::fabs(error) <= 1.96 * std::sqrt(e.variance);
            std::cout << names[method] << "," << trial << "," << e.value << ","
                      << std::sqrt(e.variance) << "," << e.cost << "\n";
        }
        const double rmse = std::sqrt(errors.m2 / nTrials + errors.mean * errors.mean);
        std::cout << "summary " << names[method] << " bias=" << errors.mean
                  << " rmse=" << rmse << " mean_variance=" << sumVar / nTrials
                  << " coverage=" << covered << "/" << nTrials
                  << " mean_steps=" << totalCost / nTrials << "\n";
    }
}

