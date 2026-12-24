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

struct Source {
    int centerX, centerY, centerZ;
    double lineFraction;
};

struct Sample {
    double mean = 0.0, variance = 0.0, steps = 0.0, maxScore = 0.0;
};

static Sample sample(const Model& m, const std::vector<double>& f, const Source& src,
                     int n, std::uint64_t seed, bool window) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_int_distribution<int> line(1, m.gy);
    std::uniform_int_distribution<int> depth(1, m.gz);
    Moments stats;
    Sample out;
    for (int i = 0; i < n; ++i) {
        int x = src.centerX, y = src.centerY, z = src.centerZ;
        if (u(rng) < src.lineFraction) {
            x = 1;
            y = line(rng);
            z = depth(rng);
        }
        const double wRef = f[nodeIndex(m, x, y, z)];
        const WalkOut w = runHistory(rng, m, f, f, wRef, window ? 0.10 : 0.0,
                                     window ? 4.0 : 0.0, x, y, z);
        stats.add(w.score);
        out.steps += static_cast<double>(w.cost);
        out.maxScore = std::max(out.maxScore, w.score);
    }
    out.mean = stats.mean;
    out.variance = stats.variance();
    return out;
}

int main() {
    constexpr int trials = 30, pilotN = 10000, mainN = 20000;
    constexpr double theta = 15.0;
    struct Case {
        const char* name;
        int gx, gy, gz, barrier, centerX, fieldSteps;
        double absorptionScale, fraction;
    };
    const std::array<Case, 6> cases = {{
        {"3D narrow source", 18, 14, 12, 11, 9, 32, 0.9, 0.0},
        {"3D mixed source", 18, 14, 12, 11, 9, 32, 0.9, 0.25},
        {"3D line source", 18, 14, 12, 11, 9, 32, 0.9, 1.0},
        {"3D stronger absorption", 20, 12, 10, 13, 10, 36, 1.4, 0.0},
        {"2D narrow source", 32, 24, 1, 19, 16, 48, 1.1, 0.0},
        {"2D mixed source", 32, 24, 1, 19, 16, 48, 1.1, 0.5},
    }};
    std::cout << std::setprecision(9) << "Exp087 holdout, frozen AND threshold=" << theta
              << ", pilots=2x" << pilotN << ", main=" << mainN << ", trials=" << trials << "\n";
    for (size_t ci = 0; ci < cases.size(); ++ci) {
        const auto& c = cases[ci];
        Model m;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dim = c.gz == 1 ? 2 : 3;
        m.dirs = 2 * m.dim;
        m.bx = c.barrier; m.aScale = c.absorptionScale;
        m.px = m.py = m.pz = true;
        Source src{c.centerX, m.gy / 2, std::max(1, m.gz / 2), c.fraction};
        std::vector<double> f(m.size(), 0.0), ref(m.size(), 0.0), work(m.size());
        for (int i = 0; i < c.fieldSteps; ++i) jacobiStep(m, f, work);
        for (int i = 0; i < 500; ++i) jacobiStep(m, ref, work);
        residual(m, ref, work);
        double residualMax = 0.0, lineMean = 0.0;
        for (double r : work) residualMax = std::max(residualMax, std::fabs(r));
        for (int z = 1; z <= m.gz; ++z)
            for (int y = 1; y <= m.gy; ++y)
                lineMean += ref[nodeIndex(m, 1, y, z)] / (m.gy * m.gz);
        const double truth = (1.0 - src.lineFraction) * ref[nodeIndex(m, src.centerX, src.centerY, src.centerZ)]
                             + src.lineFraction * lineMean;
        double minF = *std::min_element(f.begin(), f.end());
        if (!(minF > 0.0 && truth > 0.0)) return 1;
        std::cout << "\ncase=" << c.name << " truth=" << truth << " residual=" << residualMax
                  << " min_field=" << minF << "\n";
        std::array<Moments, 3> errors, squares, costs;
        int selected = 0;
        for (int t = 0; t < trials; ++t) {
            const std::uint64_t seed = 8700000000ULL + ci * 100000ULL + t * 100ULL;
            const Sample p1 = sample(m, f, src, pilotN, seed + 1, false);
            const Sample p2 = sample(m, f, src, pilotN, seed + 2, false);
            const double ratio1 = p1.maxScore / truth, ratio2 = p2.maxScore / truth;
            const bool use = ratio1 > theta && ratio2 > theta;
            selected += use;
            const Sample off = sample(m, f, src, mainN, seed + 3, false);
            const Sample win = sample(m, f, src, mainN, seed + 3, true);
            const std::array<Sample, 3> outcomes = {off, win, use ? win : off};
            for (int j = 0; j < 3; ++j) {
                const auto& s = outcomes[j];
                const double e = (s.mean - truth) / truth;
                const double totalSteps = s.steps + (j == 2 ? p1.steps + p2.steps : 0.0);
                errors[j].add(e); squares[j].add(e * e); costs[j].add(totalSteps);
            }
            std::cout << "trial=" << t << " pilot_ratios=" << ratio1 << "/" << ratio2
                      << " active=" << use << " pilot_steps=" << p1.steps + p2.steps
                      << " off_mean/steps=" << off.mean << "/" << off.steps
                      << " window_mean/steps=" << win.mean << "/" << win.steps << "\n";
        }
        std::cout << "activated=" << selected << "/" << trials << "\n";
        const char* names[] = {"off", "always", "selected"};
        for (int j = 0; j < 3; ++j) {
            const double mse = squares[j].mean;
            const double mseSe = std::sqrt(squares[j].variance() / trials);
            std::cout << "summary " << names[j] << " relative_bias=" << errors[j].mean
                      << " relative_rmse=" << std::sqrt(mse)
                      << " rmse_approx95=[" << std::sqrt(std::max(0.0, mse - 1.96 * mseSe))
                      << "," << std::sqrt(mse + 1.96 * mseSe) << "]"
                      << " mean_steps=" << costs[j].mean
                      << " mse_times_steps=" << mse * costs[j].mean << "\n";
        }
    }
}
