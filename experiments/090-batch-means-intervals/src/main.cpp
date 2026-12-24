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

struct IntervalStats {
    int covered = 0;
    Moments widths;
    void add(double mean, double truth, double halfWidth) {
        covered += std::fabs(mean - truth) <= halfWidth;
        widths.add(2.0 * halfWidth / truth);
    }
};

static void report(int x, const char* name, const IntervalStats& s, int trials) {
    const double p = static_cast<double>(s.covered) / trials;
    const double z = 1.96, z2 = z * z;
    const double center = (p + z2 / (2.0 * trials)) / (1.0 + z2 / trials);
    const double half = z * std::sqrt(p * (1.0 - p) / trials + z2 / (4.0 * trials * trials))
                        / (1.0 + z2 / trials);
    std::cout << "summary x=" << x << " method=" << name << " covered=" << s.covered << "/" << trials
              << " wilson95=[" << center - half << "," << center + half << "]"
              << " mean_relative_width=" << s.widths.mean
              << " width_se=" << std::sqrt(s.widths.variance() / trials) << "\n";
}

int main() {
    constexpr int trials = 500, blocks = 40;
    const std::array<int, 4> batchCounts = {5, 10, 20, 40};
    const std::array<double, 4> tCritical = {2.776445105, 2.262157163, 2.093024054, 2.022690920};
    Model m;
    m.px = m.py = m.pz = true;
    std::vector<double> f(m.size(), 0.0), work(m.size()), reference(m.size(), 0.0);
    for (int i = 0; i < 26; ++i) jacobiStep(m, f, work);
    for (int i = 0; i < 500; ++i) jacobiStep(m, reference, work);
    residual(m, reference, work);
    double maxResidual = 0.0;
    for (double r : work) maxResidual = std::max(maxResidual, std::fabs(r));
    std::cout << std::setprecision(10) << "Exp090 fixed root interval coverage, trials=" << trials
              << " reference_residual=" << maxResidual << "\n";
    for (int x : {4, 8}) {
        const int roots = x == 4 ? 320 : 4000;
        const int perBlock = roots / blocks;
        const double truth = reference[nodeIndex(m, x, 8, 8)];
        std::array<IntervalStats, 5> intervals;
        Moments errors;
        std::array<Moments, 4> coverageDifferences;
        double totalSteps = 0.0;
        std::cout << "x=" << x << " roots=" << roots << " truth=" << truth << "\n";
        for (int trial = 0; trial < trials; ++trial) {
            std::mt19937_64 rng(9000000000ULL + 1000000ULL * x + trial);
            Moments all;
            std::array<double, blocks> blockMeans{};
            for (int b = 0; b < blocks; ++b) {
                Moments block;
                for (int i = 0; i < perBlock; ++i) {
                    const WalkOut w = runHistory(rng, m, f, f, f[nodeIndex(m, x, 8, 8)],
                                                 0.0, 0.0, x, 8, 8);
                    all.add(w.score); block.add(w.score);
                    totalSteps += static_cast<double>(w.cost);
                }
                blockMeans[b] = block.mean;
            }
            errors.add((all.mean - truth) / truth);
            const double naiveHalf = 1.96 * std::sqrt(all.variance() / roots);
            intervals[0].add(all.mean, truth, naiveHalf);
            const bool naiveCovered = std::fabs(all.mean - truth) <= naiveHalf;
            std::cout << "trial=" << trial << " mean=" << all.mean << " naive_half=" << naiveHalf;
            for (size_t k = 0; k < batchCounts.size(); ++k) {
                const int count = batchCounts[k], groupSize = blocks / count;
                Moments batches;
                for (int b = 0; b < count; ++b) {
                    double mean = 0.0;
                    for (int j = 0; j < groupSize; ++j) mean += blockMeans[b * groupSize + j] / groupSize;
                    batches.add(mean);
                }
                const double half = tCritical[k] * std::sqrt(batches.variance() / count);
                intervals[k + 1].add(all.mean, truth, half);
                const bool batchCovered = std::fabs(all.mean - truth) <= half;
                coverageDifferences[k].add(static_cast<double>(batchCovered) - static_cast<double>(naiveCovered));
                std::cout << " batch" << count << "_half=" << half;
            }
            std::cout << "\n";
        }
        std::cout << "relative_bias=" << errors.mean << " relative_rmse="
                  << std::sqrt(errors.m2 / trials + errors.mean * errors.mean)
                  << " mean_steps=" << totalSteps / trials << "\n";
        report(x, "normal", intervals[0], trials);
        const char* names[] = {"batch5_t", "batch10_t", "batch20_t", "batch40_t"};
        for (size_t k = 0; k < batchCounts.size(); ++k) {
            report(x, names[k], intervals[k + 1], trials);
            std::cout << "paired_coverage_difference x=" << x << " batches=" << batchCounts[k]
                      << " difference=" << coverageDifferences[k].mean
                      << " se=" << std::sqrt(coverageDifferences[k].variance() / trials) << "\n";
        }
    }
}
