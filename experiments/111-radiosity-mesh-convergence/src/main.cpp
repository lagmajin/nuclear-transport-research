#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

using Clock = std::chrono::steady_clock;
static double micros(Clock::time_point t) {
    return std::chrono::duration<double, std::micro>(Clock::now() - t).count();
}
struct Point { double x, y; };
static double distance(Point a, Point b) { return std::hypot(a.x - b.x, a.y - b.y); }
static Point lerp(Point a, Point b, double t) {
    return {a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
}
struct Patch { Point a, b; double length, rho, emission, p; };
struct Scene {
    std::vector<Patch> patches;
    std::vector<std::vector<double>> f, cdf;
    double rowError = 0.0, reciprocityError = 0.0;
};
static std::vector<double> cdfOf(const std::vector<double>& weights) {
    const double sum = std::accumulate(weights.begin(), weights.end(), 0.0);
    std::vector<double> cdf;
    double s = 0.0;
    for (double w : weights) { s += w / sum; cdf.push_back(s); }
    cdf.back() = 1.0;
    return cdf;
}
static int pick(const std::vector<double>& cdf, std::mt19937_64& rng) {
    const double u = std::generate_canonical<double, 53>(rng);
    return static_cast<int>(std::upper_bound(cdf.begin(), cdf.end(), u) - cdf.begin());
}
static Scene makeScene(int subdivisions) {
    constexpr std::array<Point, 4> corners = {{{0,0}, {2,0}, {2,1}, {0,1}}};
    constexpr std::array<double, 4> reflectance = {0.65, 0.75, 0.55, 0.70};
    Scene sc;
    double detectorArea = 0.0;
    for (int side = 0; side < 4; ++side) {
        for (int k = 0; k < subdivisions; ++k) {
            const double t0 = static_cast<double>(k) / subdivisions;
            const double t1 = static_cast<double>(k + 1) / subdivisions;
            const double t = 0.5 * (t0 + t1);
            const Point a = lerp(corners[side], corners[(side + 1) % 4], t0);
            const Point b = lerp(corners[side], corners[(side + 1) % 4], t1);
            const double len = distance(a, b);
            const double rho = reflectance[side] + (t < 0.5 ? -0.05 : 0.05);
            const double emission = side == 2 && t >= 0.25 && t < 0.75 ? 4.0 : 0.0;
            const double detector = side == 0 && t < 0.5 ? 1.0 :
                                    side == 3 && t < 0.5 ? 0.5 : 0.0;
            sc.patches.push_back({a, b, len, rho, emission, len * detector});
            detectorArea += len * detector;
        }
    }
    const int n = static_cast<int>(sc.patches.size());
    for (auto& p : sc.patches) p.p /= detectorArea;
    sc.f.assign(n, std::vector<double>(n));
    for (int i = 0; i < n; ++i) {
        const auto& a = sc.patches[i];
        for (int j = 0; j < n; ++j) if (i / subdivisions != j / subdivisions) {
            const auto& b = sc.patches[j];
            const double crossed = distance(a.a, b.a) + distance(a.b, b.b);
            const double uncrossed = distance(a.a, b.b) + distance(a.b, b.a);
            sc.f[i][j] = std::max(0.0, (crossed - uncrossed) / (2.0 * a.length));
        }
        const double sum = std::accumulate(sc.f[i].begin(), sc.f[i].end(), 0.0);
        sc.rowError = std::max(sc.rowError, std::fabs(sum - 1.0));
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            sc.reciprocityError = std::max(sc.reciprocityError,
                std::fabs(sc.patches[i].length * sc.f[i][j] - sc.patches[j].length * sc.f[j][i]));
    // Normalize only floating point roundoff in the crossed string row sums.
    for (auto& row : sc.f) {
        const double sum = std::accumulate(row.begin(), row.end(), 0.0);
        for (double& v : row) v /= sum;
        sc.cdf.push_back(cdfOf(row));
    }
    return sc;
}

#include <stdexcept>
static std::vector<double> solve(const Scene& sc) {
    const size_t n = sc.patches.size();
    std::vector<double> b(n, 0), next(n);
    for (int it = 0; it < 1000; ++it) {
        double delta = 0;
        for (size_t i = 0; i < n; ++i) {
            double v = sc.patches[i].emission;
            for (size_t j = 0; j < n; ++j) v += sc.patches[i].rho * sc.f[i][j] * b[j];
            next[i] = v;
            delta = std::max(delta, std::fabs(v - b[i]));
        }
        b.swap(next);
        if (delta < 1e-13) return b;
    }
    throw std::runtime_error("reference failed to converge");
}
static double solveResidual(const Scene& sc, const std::vector<double>& b) {
    double e = 0;
    for (size_t i = 0; i < b.size(); ++i) {
        double rhs = sc.patches[i].emission;
        for (size_t j = 0; j < b.size(); ++j) rhs += sc.patches[i].rho * sc.f[i][j] * b[j];
        e = std::max(e, std::fabs(b[i] - rhs));
    }
    return e;
}
static double detector(const Scene& sc, const std::vector<double>& b) {
    double v = 0;
    for (size_t i = 0; i < b.size(); ++i) v += sc.patches[i].p * b[i];
    return v;
}
static std::vector<double> guide(const Scene& sc, int k) {
    const size_t n = sc.patches.size();
    std::vector<double> b(n, 0), next(n);
    for (int it = 0; it < k; ++it) {
        for (size_t i = 0; i < n; ++i) {
            double v = sc.patches[i].emission;
            for (size_t j = 0; j < n; ++j) v += sc.patches[i].rho * sc.f[i][j] * b[j];
            next[i] = v;
        }
        b.swap(next);
    }
    for (double& v : b) v += 0.001;
    return b;
}
struct Guide {
    std::vector<double> g, denom, source, sourceWeight;
    std::vector<std::vector<double>> cdf;
};
static Guide prepare(const Scene& sc, const std::vector<double>& g) {
    const size_t n = g.size();
    Guide a;
    a.g = g;
    const double gbar = detector(sc, g);
    std::vector<double> src(n);
    a.sourceWeight.resize(n, 0);
    for (size_t i = 0; i < n; ++i) {
        src[i] = sc.patches[i].p * g[i] / gbar;
        if (src[i] > 0) a.sourceWeight[i] = sc.patches[i].p / src[i];
    }
    a.source = cdfOf(src);
    for (size_t i = 0; i < n; ++i) {
        std::vector<double> q(n + 1);
        q[0] = sc.patches[i].emission;
        for (size_t j = 0; j < n; ++j) q[j + 1] = sc.patches[i].rho * sc.f[i][j] * g[j];
        const double d = std::accumulate(q.begin(), q.end(), 0.0);
        if (!(d > 0)) throw std::runtime_error("missing support");
        a.denom.push_back(d);
        a.cdf.push_back(cdfOf(q));
    }
    return a;
}
struct Prediction {
    double low = 0, high = 0, variance = 0, residual = 0;
    int iterations = 0;
    bool finite = false, divergent = false;
};
static Prediction predict(const Scene& sc, const Guide& a, const std::vector<double>& b) {
    const size_t n = b.size();
    std::vector<std::vector<double>> M(n, std::vector<double>(n));
    std::vector<double> local(n, 0), w(n, 1), v(n, 0);
    for (size_t i = 0; i < n; ++i) {
        const double d = a.denom[i], e = sc.patches[i].emission;
        if (e > 0) {
            const double q0 = e / d;
            const double diff = e / q0 - b[i];
            local[i] += q0 * diff * diff;
        }
        for (size_t j = 0; j < n; ++j) {
            const double k = sc.patches[i].rho * sc.f[i][j];
            if (k == 0) continue;
            const double q = k * a.g[j] / d;
            if (!(q > 0)) throw std::runtime_error("missing transition support");
            M[i][j] = k * k / q;
            const double diff = k * b[j] / q - b[i];
            local[i] += q * diff * diff;
        }
    }
    Prediction p;
    for (int it = 0; it < 2000; ++it) {
        std::vector<double> y(n);
        double low = 1e300, high = 0, scale = 0;
        for (size_t i = 0; i < n; ++i) {
            double z = 0;
            for (size_t j = 0; j < n; ++j) z += M[i][j] * w[j];
            low = std::min(low, z / w[i]); high = std::max(high, z / w[i]);
            y[i] = z + w[i]; scale = std::max(scale, y[i]);
        }
        p.low = low; p.high = high;
        for (size_t i = 0; i < n; ++i) w[i] = y[i] / scale;
        if (high - low < 1e-10 * std::max(1.0, high)) break;
    }
    p.finite = p.high + 1e-12 < 1;
    p.divergent = p.low > 1 + 1e-12;
    if (!p.finite) return p;
    for (; p.iterations < 10000; ++p.iterations) {
        std::vector<double> next(n);
        p.residual = 0;
        for (size_t i = 0; i < n; ++i) {
            next[i] = local[i];
            for (size_t j = 0; j < n; ++j) next[i] += M[i][j] * v[j];
            p.residual = std::max(p.residual, std::fabs(next[i] - v[i]) / w[i]);
        }
        if (p.residual < 1e-14) break;
        v.swap(next);
    }
    if (p.iterations == 10000) throw std::runtime_error("variance solve failed");
    const double truth = detector(sc, b);
    const double gbar = detector(sc, a.g);
    for (size_t i = 0; i < n; ++i) {
        const double q = sc.patches[i].p * a.g[i] / gbar;
        if (q == 0) continue;
        const double weight = sc.patches[i].p / q;
        const double diff = weight * b[i] - truth;
        p.variance += q * (diff * diff + weight * weight * v[i]);
    }
    return p;
}
struct Walk { double value = 0; long long visits = 0; };
static Walk guided(const Guide& a, std::mt19937_64& rng) {
    int i = pick(a.source, rng);
    double weight = a.sourceWeight[i];
    Walk out;
    while (true) {
        ++out.visits;
        const int ev = pick(a.cdf[i], rng);
        if (ev == 0) {
            out.value = weight * a.denom[i];
            if (!std::isfinite(out.value)) throw std::runtime_error("nonfinite score");
            return out;
        }
        const int j = ev - 1;
        weight *= a.denom[i] / a.g[j];
        i = j;
    }
}
struct Stats {
    int n = 0;
    double mean = 0, m2 = 0, maxAbs = 0;
    long long visits = 0;
    void add(Walk x) {
        ++n;
        const double d = x.value - mean;
        mean += d / n; m2 += d * (x.value - mean);
        maxAbs = std::max(maxAbs, std::fabs(x.value)); visits += x.visits;
    }
    double var() const { return m2 / (n - 1); }
};
int main() {
    constexpr int trials = 50, roots = 3000;
    std::ofstream raw("experiments/111-radiosity-mesh-convergence/results/exp111-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "patches,guide_steps,trial,mean,variance,se,visits,max_abs,elapsed_us\n";
    std::cout << std::setprecision(10) << "Exp111 guided radiosity mesh refinement\n"
              << "trials=" << trials << " roots=" << roots << "\n";
    for (int sub : {4, 8, 16, 32, 64, 128, 256}) {
        const auto start = Clock::now();
        const auto sc = makeScene(sub);
        const double geometryUs = micros(start);
        const auto ref = solve(sc);
        const double truth = detector(sc, ref), res = solveResidual(sc, ref);
        double maxRho = 0;
        for (const auto& p : sc.patches) maxRho = std::max(maxRho, p.rho);
        std::cout << "patches=" << sc.patches.size() << " reference=" << truth
                  << " residual=" << res << " reference_error_bound=" << res / (1 - maxRho)
                  << " row_error=" << sc.rowError << " reciprocity_error=" << sc.reciprocityError
                  << " geometry_us=" << geometryUs << "\n";
        if (sub > 64) continue;
        for (int steps : {1, 4, 16, 64}) {
            const auto setup = Clock::now();
            const auto g = guide(sc, steps);
            const auto a = prepare(sc, g);
            const double setupUs = micros(setup);
            const auto p = predict(sc, a, ref);
            double err2 = 0, var = 0, visits = 0, maxAbs = 0, elapsed = 0;
            int cover = 0;
            for (int t = 0; t < trials; ++t) {
                std::mt19937_64 rng(11100000ULL + static_cast<std::uint64_t>(sub) * 1000 + t);
                Stats st;
                const auto startWalk = Clock::now();
                for (int j = 0; j < roots; ++j) st.add(guided(a, rng));
                const double us = micros(startWalk), se = std::sqrt(st.var() / roots);
                const double e = st.mean - truth;
                elapsed += us; err2 += e * e; var += st.var(); visits += st.visits;
                maxAbs = std::max(maxAbs, st.maxAbs);
                cover += std::fabs(e) <= 1.96 * se;
                raw << sc.patches.size() << ',' << steps << ',' << t << ',' << st.mean << ','
                    << st.var() << ',' << se << ',' << st.visits << ',' << st.maxAbs << ',' << us << '\n';
            }
            std::cout << "  guide=" << steps << " rho=[" << p.low << ',' << p.high << "] status="
                      << (p.finite ? "finite" : (p.divergent ? "divergent" : "uncertain"))
                      << " theory_variance=";
            if (p.finite) std::cout << p.variance << " residual=" << p.residual << " iterations=" << p.iterations;
            else std::cout << "NA residual=NA iterations=NA";
            std::cout << " empirical_variance=" << var / trials << " rmse=" << std::sqrt(err2 / trials)
                      << " coverage=" << cover << '/' << trials << " visits_per_root=" << visits / (trials * roots)
                      << " max_abs=" << maxAbs << " setup_us=" << setupUs << " mean_trial_us=" << elapsed / trials << "\n";
        }
    }
}
