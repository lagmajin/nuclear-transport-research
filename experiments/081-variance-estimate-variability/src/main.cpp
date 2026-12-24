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


static std::vector<double> makeField(const Model& m, int steps) {
    std::vector<double> f(static_cast<size_t>(m.size()), 0.0), r(f.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, r);
    return f;
}

#include <fstream>
#include <stdexcept>

static std::uint64_t mixSeed(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Raw moments of the score divided by the reference, shifted by one.
struct Moments {
    std::uint64_t n = 0;
    double a = 0, b = 0, c = 0, d = 0, maxAbs = 0;
    void add(double y) {
        if (!std::isfinite(y)) throw std::runtime_error("nonfinite score");
        ++n;
        const double y2 = y * y;
        a += y; b += y2; c += y2 * y; d += y2 * y2;
        maxAbs = std::max(maxAbs, std::fabs(y));
    }
    void merge(const Moments& o) {
        n += o.n; a += o.a; b += o.b; c += o.c; d += o.d;
        maxAbs = std::max(maxAbs, o.maxAbs);
    }
    double variance() const {
        return n > 1 ? (b - a * a / n) / (n - 1) : 0;
    }
    double fourth() const {
        const double m = a / n;
        return std::max(0.0, d / n - 4 * m * c / n + 6 * m * m * b / n - 3 * m * m * m * m);
    }
};

struct Summary {
    int n = 0;
    double mean = 0, m2 = 0;
    void add(double x) {
        ++n;
        const double delta = x - mean;
        mean += delta / n;
        m2 += delta * (x - mean);
    }
    double cv() const {
        return n > 1 && mean > 0 ? std::sqrt(m2 / (n - 1)) / mean : 0;
    }
};

int main() {
    constexpr int B = 40, H = 100000;
    Model m;
    m.px = m.py = m.pz = true;
    const auto ref = makeField(m, 500);
    const auto f = makeField(m, 26);
    std::vector<double> r(ref.size());
    residual(m, ref, r);
    double maxResidual = 0;
    for (double v : r) maxResidual = std::max(maxResidual, std::fabs(v));
    std::ofstream raw("experiments/081-variance-estimate-variability/results/exp081-batches.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "x,method,batch,n,mean_error,variance,central_fourth,max_abs_error\n";
    std::cout << std::setprecision(6);
    std::cout << "Exp081 variance estimator variability\n";
    std::cout << "B=" << B << " H=" << H << " reference_residual=" << maxResidual << "\n";
    for (int x : {4, 8, 12}) for (bool window : {false, true}) {
        const int idx = static_cast<int>(nodeIndex(m, x, m.gy / 2, m.gz / 2));
        const double truth = ref[idx];
        std::vector<Moments> batches(B);
        Moments pool;
        for (int j = 0; j < B; ++j) {
            std::mt19937_64 rng(mixSeed(81000000ULL + x * 10000ULL + (window ? 1000ULL : 0ULL) + j));
            for (int k = 0; k < H; ++k) {
                const auto w = runHistory(rng, m, f, f, f[idx], window ? 0.10 : 0.0,
                                          window ? 4.0 : 0.0, x, m.gy / 2, m.gz / 2);
                batches[j].add(w.score / truth - 1.0);
            }
            const auto& t = batches[j];
            raw << x << ',' << (window ? "window" : "off") << ',' << j << ',' << t.n
                << ',' << t.a / t.n << ',' << t.variance() << ',' << t.fourth()
                << ',' << t.maxAbs << '\n';
            pool.merge(t);
        }
        const double variance = pool.variance();
        const double mu4 = pool.fourth();
        const double kurt = mu4 / (variance * variance);
        std::cout << "\nx=" << x << " method=" << (window ? "window" : "off")
                  << " relative_variance=" << variance << " kurtosis_est=" << kurt
                  << " max_abs_error=" << pool.maxAbs << "\n";
        for (int group : {1, 5, 10}) {
            Summary s;
            for (int j = 0; j + group <= B; j += group) {
                Moments block;
                for (int k = 0; k < group; ++k) block.merge(batches[j + k]);
                s.add(block.variance());
            }
            const double n = static_cast<double>(H) * group;
            // Formula assumes iid observations and finite population fourth moment.
            const double predicted = std::sqrt(std::max(0.0, (kurt - (n - 3) / (n - 1)) / n));
            std::cout << "group_n=" << static_cast<int>(n) << " independent_groups=" << s.n
                      << " observed_variance_cv=" << s.cv()
                      << " plugin_cv=" << predicted << "\n";
        }
    }
}
