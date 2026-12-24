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


int main() {
    Model m;
    m.px = m.py = m.pz = true;
    constexpr int roots = 12000, trials = 200;
    const std::array<int, 3> xs = {2, 8, 12};
    const std::array<double, 3> p = {0.2, 0.5, 0.3};
    const std::array<std::array<int, 3>, 3> orders = {{{0,1,2}, {0,2,1}, {1,0,2}}};
    std::vector<double> f(m.size(), 0), ref(m.size(), 0), work(m.size());
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, ref, work);
    std::array<double, 3> truthX{};
    double truth = 0;
    for (int j = 0; j < 3; ++j) {
        truthX[j] = ref[nodeIndex(m, xs[j], 8, 8)];
        truth += p[j] * truthX[j];
    }
    auto select = [&](double u, const std::array<int, 3>& order) {
        double acc = 0;
        for (int j : order) {
            acc += p[j];
            if (u < acc) return j;
        }
        return order[2];
    };
    auto walk = [&](std::mt19937_64& rng, int j) {
        const int x = xs[j];
        return runHistory(rng, m, f, f, f[nodeIndex(m, x, 8, 8)], 0, 0, x, 8, 8);
    };
    std::cout << std::setprecision(10) << "Exp098 antithetic source selection truth=" << truth
              << " roots=" << roots << " trials=" << trials << "\n";
    for (int k = 0; k < 3; ++k) {
        double lo[3], hi[3], acc = 0, cross = 0;
        for (int a = 0; a < 3; ++a) {
            lo[a] = acc; acc += p[orders[k][a]]; hi[a] = acc;
        }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            const double overlap = std::max(0.0, std::min(hi[a], 1 - lo[b]) -
                                                   std::max(lo[a], 1 - hi[b]));
            cross += overlap * truthX[orders[k][a]] * truthX[orders[k][b]];
        }
        std::cout << "order=" << orders[k][0] << orders[k][1] << orders[k][2]
                  << " predicted_source_covariance=" << cross - truth * truth << "\n";
    }
    const char* names[] = {"iid", "control", "anti012", "anti021", "anti102", "stratified"};
    for (int method = 0; method < 6; ++method) {
        Stats errors;
        double mse = 0, predicted = 0, steps = 0;
        int coverage = 0;
        for (int trial = 0; trial < trials; ++trial) {
            std::mt19937_64 rng(980000000ULL + method * 100000ULL + trial);
            std::uniform_real_distribution<double> u(0, 1);
            double estimate = 0, variance = 0, cost = 0;
            if (method == 5) {
                for (int j = 0; j < 3; ++j) {
                    const int n = static_cast<int>(std::lround(roots * p[j]));
                    Stats s;
                    for (int i = 0; i < n; ++i) s.add(walk(rng, j));
                    estimate += p[j] * s.mean;
                    variance += p[j] * p[j] * s.variance() / n;
                    cost += s.cost;
                }
            } else {
                Stats pairs;
                for (int i = 0; i < roots / 2; ++i) {
                    const double a = u(rng);
                    const auto& order = orders[method >= 2 ? method - 2 : 0];
                    const int j = select(a, order);
                    const int l = select(method >= 2 ? 1 - a : u(rng), order);
                    const WalkOut y = walk(rng, j), z = walk(rng, l);
                    double score = (y.score + z.score) / 2;
                    if (method == 1) {
                        const double fj = f[nodeIndex(m, xs[j], 8, 8)];
                        const double fl = f[nodeIndex(m, xs[l], 8, 8)];
                        double ef = 0;
                        for (int h = 0; h < 3; ++h) ef += p[h] * f[nodeIndex(m, xs[h], 8, 8)];
                        score += ef - (fj + fl) / 2;
                    }
                    pairs.add({score, y.cost + z.cost});
                }
                estimate = pairs.mean;
                variance = pairs.variance() / pairs.n;
                cost = pairs.cost;
            }
            const double error = estimate - truth;
            errors.add({error, 0});
            mse += error * error;
            predicted += variance;
            steps += cost;
            coverage += std::fabs(error) <= 1.96 * std::sqrt(variance);
            std::cout << "trial," << names[method] << "," << trial << "," << estimate
                      << "," << std::sqrt(variance) << "," << cost << "\n";
        }
        std::cout << "summary " << names[method] << " bias=" << errors.mean
                  << " bias_se=" << std::sqrt(errors.variance() / trials)
                  << " rmse=" << std::sqrt(mse / trials)
                  << " mean_variance=" << predicted / trials
                  << " mean_steps=" << steps / trials << " coverage=" << coverage << "/" << trials << "\n";
    }
}
