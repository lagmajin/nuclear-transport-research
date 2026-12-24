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
static std::vector<double> solve(const Scene& sc) {
    const int n = static_cast<int>(sc.patches.size());
    std::vector<std::vector<double>> a(n, std::vector<double>(n + 1));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) a[i][j] = (i == j ? 1.0 : 0.0) - sc.patches[i].rho * sc.f[i][j];
        a[i][n] = sc.patches[i].emission;
    }
    for (int k = 0; k < n; ++k) {
        int piv = k;
        for (int i = k + 1; i < n; ++i) if (std::fabs(a[i][k]) > std::fabs(a[piv][k])) piv = i;
        std::swap(a[k], a[piv]);
        const double d = a[k][k];
        for (int j = k; j <= n; ++j) a[k][j] /= d;
        for (int i = 0; i < n; ++i) if (i != k) {
            const double v = a[i][k];
            for (int j = k; j <= n; ++j) a[i][j] -= v * a[k][j];
        }
    }
    std::vector<double> b(n);
    for (int i = 0; i < n; ++i) b[i] = a[i][n];
    return b;
}
static double solveResidual(const Scene& sc, const std::vector<double>& b) {
    double result = 0.0;
    for (size_t i = 0; i < b.size(); ++i) {
        double rhs = sc.patches[i].emission;
        for (size_t j = 0; j < b.size(); ++j) rhs += sc.patches[i].rho * sc.f[i][j] * b[j];
        result = std::max(result, std::fabs(b[i] - rhs));
    }
    return result;
}
static double detector(const Scene& sc, const std::vector<double>& b) {
    double v = 0.0;
    for (size_t i = 0; i < b.size(); ++i) v += sc.patches[i].p * b[i];
    return v;
}
static std::vector<double> guide(const Scene& sc, int k) {
    const size_t n = sc.patches.size();
    std::vector<double> b(n), next(n);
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
struct Guided {
    std::vector<double> sourceCdf, g;
    std::vector<std::vector<double>> cdf;
    std::vector<double> denom;
    double sourceMean = 0.0;
};
static Guided makeGuided(const Scene& sc, const std::vector<double>& g) {
    Guided out;
    out.g = g;
    out.sourceMean = detector(sc, g);
    std::vector<double> source(g.size());
    for (size_t i = 0; i < g.size(); ++i) source[i] = sc.patches[i].p * g[i];
    out.sourceCdf = cdfOf(source);
    for (size_t i = 0; i < g.size(); ++i) {
        std::vector<double> w(g.size() + 1);
        w[0] = sc.patches[i].emission;
        for (size_t j = 0; j < g.size(); ++j) w[j + 1] = sc.patches[i].rho * sc.f[i][j] * g[j];
        out.denom.push_back(std::accumulate(w.begin(), w.end(), 0.0));
        out.cdf.push_back(cdfOf(w));
    }
    return out;
}
struct Walk { double value = 0.0; long long visits = 0; };
static Walk analog(const Scene& sc, const std::vector<double>& sourceCdf, std::mt19937_64& rng,
                   const std::vector<double>* control, double controlMean) {
    int i = pick(sourceCdf, rng);
    const int start = i;
    Walk out;
    while (true) {
        ++out.visits;
        const auto& p = sc.patches[i];
        out.value += p.emission;
        if (std::generate_canonical<double, 53>(rng) >= p.rho) break;
        i = pick(sc.cdf[i], rng);
    }
    if (control) out.value += controlMean - (*control)[start];
    return out;
}
static Walk guided(const Guided& g, std::mt19937_64& rng) {
    int i = pick(g.sourceCdf, rng);
    double weight = g.sourceMean / g.g[i];
    Walk out;
    while (true) {
        ++out.visits;
        const int event = pick(g.cdf[i], rng);
        if (event == 0) { out.value = weight * g.denom[i]; break; }
        const int next = event - 1;
        weight *= g.denom[i] / g.g[next];
        i = next;
    }
    return out;
}
static std::pair<double, double> momentRadius(const Scene& sc, const Guided& g) {
    const size_t n = g.g.size();
    std::vector<double> x(n, 1.0), y(n);
    double lo = 0.0, hi = 0.0;
    for (int it = 0; it < 2000; ++it) {
        lo = 1e300; hi = 0.0;
        double mx = 0.0;
        for (size_t i = 0; i < n; ++i) {
            double v = 0.0;
            for (size_t j = 0; j < n; ++j)
                v += sc.patches[i].rho * sc.f[i][j] * g.denom[i] * x[j] / g.g[j];
            const double ratio = v / x[i];
            lo = std::min(lo, ratio); hi = std::max(hi, ratio);
            y[i] = v + x[i]; // shift to avoid periodic power iteration
            mx = std::max(mx, y[i]);
        }
        for (size_t i = 0; i < n; ++i) x[i] = y[i] / mx;
        if (hi - lo < 1e-10 * std::max(1.0, hi)) break;
    }
    return {lo, hi};
}
struct BatchStats {
    int n = 0;
    double mean = 0.0, m2 = 0.0, maxAbs = 0.0;
    long long visits = 0;
    void add(const Walk& w) {
        ++n;
        const double d = w.value - mean;
        mean += d / n;
        m2 += d * (w.value - mean);
        maxAbs = std::max(maxAbs, std::fabs(w.value));
        visits += w.visits;
    }
    double se() const { return std::sqrt(std::max(0.0, m2 / (n - 1) / n)); }
};
struct Summary {
    double error = 0.0, error2 = 0.0, se = 0.0, visits = 0.0, us = 0.0, maxAbs = 0.0;
    int coverage = 0;
};
int main() {
    constexpr int roots = 5000, trials = 100;
    constexpr std::array<int, 3> ks = {1, 4, 16};
    constexpr const char* methods[] = {"analog", "source_control", "guided"};
    const auto geometryStart = Clock::now();
    const Scene sc = makeScene(4);
    const double geometryUs = micros(geometryStart);
    const auto ref = solve(sc);
    const double truth = detector(sc, ref);
    const auto sourceCdf = [&]() {
        std::vector<double> p;
        for (const auto& patch : sc.patches) p.push_back(patch.p);
        return cdfOf(p);
    }();
    std::ofstream raw("experiments/100-diffuse-radiosity-cg/results/exp100-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "guide_steps,method,trial,estimate,se,error,visits,elapsed_us,max_abs_sample\n";
    std::cout << std::setprecision(10);
    std::cout << "Exp100 2D diffuse radiosity\n16 patches truth=" << truth
              << " solve_residual=" << solveResidual(sc, ref)
              << " geometry_us=" << geometryUs << " row_error=" << sc.rowError
              << " reciprocity_error=" << sc.reciprocityError << "\n";
    for (int sub : {8, 16}) {
        const Scene refined = makeScene(sub);
        const auto refinedRef = solve(refined);
        std::cout << "patches=" << refined.patches.size() << " truth=" << detector(refined, refinedRef)
                  << " solve_residual=" << solveResidual(refined, refinedRef) << " row_error=" << refined.rowError
                  << " reciprocity_error=" << refined.reciprocityError << "\n";
    }
    for (int k : ks) {
        const auto start = Clock::now();
        const auto g = guide(sc, k);
        const Guided proposal = makeGuided(sc, g);
        const double setupUs = micros(start);
        const auto bounds = momentRadius(sc, proposal);
        const double cm = detector(sc, g);
        std::cout << "\nguide_steps=" << k << " guide_setup_us=" << setupUs
                  << " moment_radius_bounds=" << bounds.first << "/" << bounds.second << "\n";
        std::array<Summary, 3> sums{};
        for (int trial = 0; trial < trials; ++trial) {
            for (int order = 0; order < 3; ++order) {
                const int method = (order + trial) % 3;
                std::mt19937_64 rng(1000000ULL + k * 10000ULL + trial * 7ULL + (method == 2 ? 1ULL : 0ULL));
                const auto t = Clock::now();
                BatchStats stats;
                for (int r = 0; r < roots; ++r) {
                    const Walk w = method == 2 ? guided(proposal, rng)
                        : analog(sc, sourceCdf, rng, method == 1 ? &g : nullptr, cm);
                    stats.add(w);
                }
                const double us = micros(t), error = stats.mean - truth, se = stats.se();
                Summary& a = sums[method];
                a.error += error; a.error2 += error * error; a.se += se;
                a.visits += static_cast<double>(stats.visits); a.us += us;
                a.maxAbs = std::max(a.maxAbs, stats.maxAbs);
                a.coverage += std::fabs(error) <= 1.96 * se;
                raw << k << ',' << methods[method] << ',' << trial << ',' << stats.mean << ','
                    << se << ',' << error << ',' << stats.visits << ',' << us << ',' << stats.maxAbs << '\n';
            }
        }
        for (int j = 0; j < 3; ++j) {
            const auto& a = sums[j];
            std::cout << methods[j] << " bias=" << a.error / trials
                      << " rmse=" << std::sqrt(a.error2 / trials)
                      << " mean_se=" << a.se / trials << " coverage=" << a.coverage << "/" << trials
                      << " mean_visits=" << a.visits / trials << " mean_us=" << a.us / trials
                      << " max_abs_sample=" << a.maxAbs << "\n";
        }
    }
}
