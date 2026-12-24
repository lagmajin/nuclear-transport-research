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

#include <stdexcept>
struct Mixture {
    std::vector<double> source, sourceWeight;
    std::vector<std::vector<double>> cdf, weight;
    std::vector<std::vector<double>> q;
    std::vector<double> stop, score;
};
static Mixture makeMix(const Scene& sc, const std::vector<double>& g,
                       double analog, double sourceAnalog) {
    const int n = static_cast<int>(g.size());
    Mixture a;
    double gbar = detector(sc, g);
    std::vector<double> sp(n);
    a.sourceWeight.resize(n, 0);
    for (int i = 0; i < n; ++i) {
        const double p = sc.patches[i].p;
        sp[i] = sourceAnalog * p + (1 - sourceAnalog) * p * g[i] / gbar;
        if (sp[i] > 0) a.sourceWeight[i] = p / sp[i];
    }
    a.source = cdfOf(sp);
    a.q.assign(n, std::vector<double>(n, 0));
    a.weight.assign(n, std::vector<double>(n, 0));
    a.stop.resize(n); a.score.resize(n);
    for (int i = 0; i < n; ++i) {
        const auto& p = sc.patches[i];
        double denom = p.emission;
        for (int j = 0; j < n; ++j) denom += p.rho * sc.f[i][j] * g[j];
        if (!(denom > 0)) throw std::runtime_error("invalid guide denominator");
        const double q0 = analog * (1 - p.rho) + (1 - analog) * p.emission / denom;
        a.stop[i] = q0;
        a.score[i] = q0 > 0 ? p.emission / q0 : 0;
        std::vector<double> event(n + 1, 0);
        event[0] = q0;
        for (int j = 0; j < n; ++j) {
            const double target = p.rho * sc.f[i][j];
            const double q = analog * target + (1 - analog) * target * g[j] / denom;
            if (target > 0 && !(q > 0)) throw std::runtime_error("missing transition support");
            a.q[i][j] = q;
            a.weight[i][j] = q > 0 ? target / q : 0;
            event[j + 1] = q;
        }
        a.cdf.push_back(cdfOf(event));
    }
    return a;
}
struct Walk { double value = 0; long long visits = 0; };
static Walk mixed(const Mixture& a, std::mt19937_64& rng) {
    int i = pick(a.source, rng);
    double w = a.sourceWeight[i];
    Walk out;
    while (true) {
        ++out.visits;
        const int ev = pick(a.cdf[i], rng);
        if (ev == 0) {
            out.value = w * a.score[i];
            if (!std::isfinite(out.value)) throw std::runtime_error("nonfinite path score");
            return out;
        }
        const int j = ev - 1;
        w *= a.weight[i][j];
        i = j;
    }
}
static Walk analogWalk(const Scene& sc, const std::vector<double>& source,
                       std::mt19937_64& rng) {
    int i = pick(source, rng);
    Walk w;
    while (true) {
        ++w.visits;
        w.value += sc.patches[i].emission;
        if (std::generate_canonical<double, 53>(rng) >= sc.patches[i].rho) return w;
        i = pick(sc.cdf[i], rng);
    }
}
struct Moment {
    double low = 0, high = 0, variance = 0, residual = 0;
    int iterations = 0;
    bool finite = false, divergent = false;
};
static Moment moments(const Scene& sc, const Mixture& a, double truth,
                      double sourceAnalog, const std::vector<double>& g) {
    const int n = static_cast<int>(g.size());
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0));
    std::vector<double> r(n, 0), w(n, 1), u(n, 0);
    for (int i = 0; i < n; ++i) {
        if (a.stop[i] > 0) r[i] = sc.patches[i].emission * sc.patches[i].emission / a.stop[i];
        for (int j = 0; j < n; ++j) {
            const double t = sc.patches[i].rho * sc.f[i][j];
            if (a.q[i][j] > 0) M[i][j] = t * t / a.q[i][j];
        }
    }
    Moment m;
    for (int it = 0; it < 2000; ++it) {
        std::vector<double> y(n);
        double lo = 1e300, hi = 0, scale = 0;
        for (int i = 0; i < n; ++i) {
            double v = 0;
            for (int j = 0; j < n; ++j) v += M[i][j] * w[j];
            lo = std::min(lo, v / w[i]); hi = std::max(hi, v / w[i]);
            y[i] = w[i] + v; scale = std::max(scale, y[i]);
        }
        m.low = lo; m.high = hi;
        for (int i = 0; i < n; ++i) w[i] = y[i] / scale;
        if (hi - lo < 1e-11 * std::max(1.0, hi)) break;
    }
    m.finite = m.high + 1e-12 < 1;
    m.divergent = m.low > 1 + 1e-12;
    if (!m.finite) return m;
    for (; m.iterations < 100000; ++m.iterations) {
        std::vector<double> next(n);
        m.residual = 0;
        for (int i = 0; i < n; ++i) {
            next[i] = r[i];
            for (int j = 0; j < n; ++j) next[i] += M[i][j] * u[j];
            m.residual = std::max(m.residual, std::fabs(next[i] - u[i]) / w[i]);
        }
        if (m.residual < 1e-13) break;
        u.swap(next);
    }
    if (m.iterations == 100000) throw std::runtime_error("moment solve did not converge");
    const double gbar = detector(sc, g);
    double second = 0;
    for (int i = 0; i < n; ++i) {
        const double p = sc.patches[i].p;
        const double q = sourceAnalog * p + (1 - sourceAnalog) * p * g[i] / gbar;
        if (q > 0) second += p * p * u[i] / q;
    }
    m.variance = std::max(0.0, second - truth * truth);
    return m;
}
struct Stats {
    int n = 0;
    double mean = 0, m2 = 0, maxAbs = 0;
    long long visits = 0;
    void add(Walk w) {
        ++n; const double d = w.value - mean;
        mean += d / n; m2 += d * (w.value - mean);
        maxAbs = std::max(maxAbs, std::fabs(w.value)); visits += w.visits;
    }
    double variance() const { return m2 / (n - 1); }
};
int main() {
    constexpr int trials = 100, roots = 5000;
    const auto geometryStart = Clock::now();
    const Scene sc = makeScene(4);
    const double geometryUs = micros(geometryStart);
    const auto ref = solve(sc);
    const double truth = detector(sc, ref);
    std::vector<double> p;
    for (const auto& patch : sc.patches) p.push_back(patch.p);
    const auto source = cdfOf(p);
    std::ofstream raw("experiments/106-defensive-radiosity/results/exp106-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "guide_steps,analog_mix,source_mix,trial,mean,variance,se,visits,max_abs,elapsed_us\n";
    std::cout << std::setprecision(9) << "Exp106 defensive radiosity\n"
              << "truth=" << truth << " residual=" << solveResidual(sc, ref)
              << " geometry_us=" << geometryUs << " trials=" << trials << " roots=" << roots << "\n";
    for (int k : {1, 4}) {
        const auto gs = Clock::now();
        const auto g = guide(sc, k);
        const double guideUs = micros(gs);
        for (double a : {0.0, 0.05, 0.25, 0.5, 0.8, 1.0}) {
            for (double b : {0.0, 0.25, 1.0}) {
                const auto setup = Clock::now();
                const auto mix = makeMix(sc, g, a, b);
                const double setupUs = micros(setup);
                const auto cert = moments(sc, mix, truth, b, g);
                double err2 = 0, sumVar = 0, visits = 0, elapsed = 0, maxAbs = 0;
                int cover = 0;
                for (int t = 0; t < trials; ++t) {
                    std::mt19937_64 rng(10600000ULL + t);
                    Stats st;
                    const auto start = Clock::now();
                    for (int j = 0; j < roots; ++j) st.add(mixed(mix, rng));
                    const double us = micros(start);
                    const double se = std::sqrt(st.variance() / roots);
                    const double e = st.mean - truth;
                    err2 += e * e; sumVar += st.variance(); visits += static_cast<double>(st.visits);
                    elapsed += us; maxAbs = std::max(maxAbs, st.maxAbs);
                    cover += std::fabs(e) <= 1.96 * se;
                    raw << k << ',' << a << ',' << b << ',' << t << ',' << st.mean << ','
                        << st.variance() << ',' << se << ',' << st.visits << ',' << st.maxAbs << ',' << us << '\n';
                }
                std::cout << "guide=" << k << " analog_mix=" << a << " source_mix=" << b
                          << " rho=[" << cert.low << ',' << cert.high << "] status="
                          << (cert.finite ? "finite" : (cert.divergent ? "divergent" : "uncertain"))
                          << " theory_var=";
                if (cert.finite) {
                    std::cout << cert.variance << " solve_residual=" << cert.residual
                              << " iterations=" << cert.iterations;
                } else {
                    std::cout << "NA solve_residual=NA iterations=NA";
                }
                std::cout << " empirical_var=" << sumVar / trials
                          << " rmse=" << std::sqrt(err2 / trials) << " coverage=" << cover << "/" << trials
                          << " visits_per_root=" << visits / (trials * roots)
                          << " max_abs=" << maxAbs << " mean_trial_us=" << elapsed / trials
                          << " guide_us=" << guideUs << " mix_us=" << setupUs << "\n";
            }
        }
    }
    std::cout << "Analog additive reference\n";
    double e2 = 0, v = 0, visits = 0;
    int cover = 0;
    for (int t = 0; t < trials; ++t) {
        std::mt19937_64 rng(10600000ULL + t);
        Stats st;
        for (int j = 0; j < roots; ++j) st.add(analogWalk(sc, source, rng));
        const double e = st.mean - truth, se = std::sqrt(st.variance() / roots);
        e2 += e * e; v += st.variance(); visits += static_cast<double>(st.visits);
        cover += std::fabs(e) <= 1.96 * se;
    }
    std::cout << "empirical_var=" << v / trials << " rmse=" << std::sqrt(e2 / trials)
              << " coverage=" << cover << "/" << trials << " visits_per_root=" << visits / (trials * roots) << "\n";
}
