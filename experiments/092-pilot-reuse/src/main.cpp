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


static int targetCount(const Stats& s, double tolerance, int cap) {
    if (!(s.mean > 0.0)) return cap;
    const double n = std::ceil(s.variance() / (tolerance * tolerance * s.mean * s.mean));
    return static_cast<int>(std::max(50.0, std::min(static_cast<double>(cap), n)));
}


int main() {
    Model m;
    m.px = m.py = m.pz = true;
    std::vector<double> f(m.size(), 0.0), work(m.size()), reference(m.size(), 0.0);
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, reference, work);
    constexpr int trials = 600, cap = 20000;
    constexpr double tolerance = 0.01, pilotWeight = 0.25;
    const char* names[] = {"production", "pooled", "fixed_weight"};
    std::cout << std::setprecision(10) << "Exp092 independent pilot reuse, trials=" << trials
              << " pilot_weight=" << pilotWeight << "\n";
    for (int x : {4, 8}) {
        const double truth = reference[nodeIndex(m, x, 8, 8)];
        for (int pilotN : {50, 500}) {
            std::array<Stats, 3> errors;
            std::array<double, 3> mse{}, seSum{};
            std::array<int, 3> coverage{};
            double totalSteps = 0.0, totalN = 0.0;
            int capped = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(92000000ULL + x * 100000ULL + pilotN * 1000ULL + trial);
                auto draw = [&](Stats& s) {
                    s.add(runHistory(rng, m, f, f, f[nodeIndex(m, x, 8, 8)],
                                     0.0, 0.0, x, 8, 8));
                };
                Stats pilot, prod;
                for (int j = 0; j < pilotN; ++j) draw(pilot);
                const int n = targetCount(pilot, tolerance, cap);
                for (int j = 0; j < n; ++j) draw(prod);
                const double w = static_cast<double>(pilotN) / (pilotN + n);
                const double diff = pilot.mean - prod.mean;
                const double pooledM2 = pilot.m2 + prod.m2 +
                    (static_cast<double>(pilotN) * n / (pilotN + n)) * diff * diff;
                const double pooledVarMean = pooledM2 / ((pilotN + n - 1.0) * (pilotN + n));
                const double values[] = {prod.mean, w * pilot.mean + (1.0 - w) * prod.mean,
                    pilotWeight * pilot.mean + (1.0 - pilotWeight) * prod.mean};
                const double vars[] = {prod.variance() / n, pooledVarMean,
                    pilotWeight * pilotWeight * pilot.variance() / pilotN +
                    (1.0 - pilotWeight) * (1.0 - pilotWeight) * prod.variance() / n};
                totalSteps += pilot.cost + prod.cost;
                totalN += n;
                capped += n == cap;
                for (int method = 0; method < 3; ++method) {
                    const double err = (values[method] - truth) / truth;
                    const double se = std::sqrt(std::max(0.0, vars[method])) / truth;
                    errors[method].add({err, 0});
                    mse[method] += err * err;
                    seSum[method] += se;
                    coverage[method] += std::fabs(err) <= 1.96 * se;
                    std::cout << "trial," << x << "," << pilotN << "," << trial << ","
                              << names[method] << "," << n << "," << err << "," << se
                              << "," << pilot.cost + prod.cost << "\n";
                }
            }
            for (int method = 0; method < 3; ++method) {
                std::cout << "summary x=" << x << " pilot=" << pilotN << " method=" << names[method]
                          << " rel_bias=" << errors[method].mean
                          << " bias_se=" << std::sqrt(errors[method].variance() / trials)
                          << " rel_rmse=" << std::sqrt(mse[method] / trials)
                          << " mean_rel_se=" << seSum[method] / trials
                          << " coverage=" << coverage[method] << "/" << trials
                          << " mean_production_n=" << totalN / trials
                          << " mean_steps=" << totalSteps / trials << " capped=" << capped << "\n";
            }
        }
    }
}
