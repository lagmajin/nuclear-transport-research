#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

struct Light { double lo, hi, radiance; };
constexpr std::array<Light, 3> lights = {{{-3.0, -1.7, 0.5}, {-0.8, 0.3, 4.0}, {1.3, 3.5, 1.2}}};
struct Shadow { double lo, hi; };
constexpr std::array<Shadow, 3> shadows = {{{0.0, 0.0}, {-0.5, 0.2}, {-2.0, 2.0}}};
constexpr double h = 2.0, defensive = 0.05;

struct Stats {
    int n = 0;
    double mean = 0.0, m2 = 0.0;
    void add(double v) {
        ++n;
        const double d = v - mean;
        mean += d / n;
        m2 += d * (v - mean);
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0.0; }
    double se() const { return std::sqrt(variance() / n); }
};

static double uniform(std::mt19937_64& rng) {
    return (static_cast<double>(rng() >> 12) + 0.5) / 4503599627370496.0;
}
static double length(int i) { return lights[i].hi - lights[i].lo; }
static double pdf(double x) {
    const double d = h * h + x * x;
    return h * h / (2.0 * d * std::sqrt(d));
}
static double value(int i, double x, Shadow sh) {
    return (x >= sh.lo && x <= sh.hi) ? 0.0 : lights[i].radiance * pdf(x);
}
static double primitive(double x, bool squared) {
    if (!squared) return x / (2.0 * std::sqrt(h * h + x * x));
    const double d = h * h + x * x;
    const double h2 = h * h, h4 = h2 * h2, h5 = h4 * h;
    return (h4 / 4.0) * (x / (4.0 * h2 * d * d) + 3.0 * x / (8.0 * h4 * d)
                         + 3.0 * std::atan(x / h) / (8.0 * h5));
}
static double integral(int i, Shadow sh, bool squared) {
    const auto& l = lights[i];
    auto span = [&](double a, double b) {
        return b > a ? primitive(b, squared) - primitive(a, squared) : 0.0;
    };
    const double base = span(l.lo, l.hi) - span(std::max(l.lo, sh.lo), std::min(l.hi, sh.hi));
    return base * (squared ? l.radiance * l.radiance : l.radiance);
}
static std::array<double, 3> normalized(std::array<double, 3> a) {
    const double sum = a[0] + a[1] + a[2];
    if (!(sum > 0.0)) return {1.0 / 3, 1.0 / 3, 1.0 / 3};
    for (double& x : a) x /= sum;
    return a;
}
static std::array<double, 3> areaProb(bool power) {
    std::array<double, 3> p{};
    for (int i = 0; i < 3; ++i) p[i] = length(i) * (power ? lights[i].radiance : 1.0);
    return normalized(p);
}
static std::array<double, 3> pilotProb(Shadow sh, int n, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::array<double, 3> p{};
    for (int i = 0; i < 3; ++i) {
        Stats sq;
        for (int j = 0; j < n; ++j) {
            const double x = lights[i].lo + length(i) * uniform(rng);
            const double f = value(i, x, sh);
            sq.add(f * f);
        }
        p[i] = length(i) * std::sqrt(sq.mean);
    }
    p = normalized(p);
    const auto base = areaProb(false);
    for (int i = 0; i < 3; ++i) p[i] = (1.0 - defensive) * p[i] + defensive * base[i];
    return p;
}
static double sample(std::mt19937_64& rng, Shadow sh, const std::array<double, 3>& p) {
    const double u = uniform(rng);
    int i = u < p[0] ? 0 : (u < p[0] + p[1] ? 1 : 2);
    const double x = lights[i].lo + length(i) * uniform(rng);
    return length(i) * value(i, x, sh) / p[i];
}
static double variance(Shadow sh, const std::array<double, 3>& p, double truth) {
    double second = 0.0;
    for (int i = 0; i < 3; ++i)
        if (p[i] > 0.0) second += length(i) * integral(i, sh, true) / p[i];
    return std::max(0.0, second - truth * truth);
}

int main() {
    constexpr int trials = 300;
    constexpr const char* names[] = {"uniform_area", "power", "oracle", "pilot8", "pilot64", "pilot512"};
    constexpr int pilotCounts[] = {0, 0, 0, 8, 64, 512};
    std::ofstream raw("experiments/103-light-selection-optimization/results/exp103-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,total_budget,method,trial,p0,p1,p2,estimate,predicted_variance,production_variance,visibility_calls\n";
    std::cout << std::setprecision(10) << "Exp103 light selection, trials=" << trials
              << " defensive=" << defensive << "\n";
    for (int s = 0; s < 3; ++s) {
        const Shadow sh = shadows[s];
        double truth = 0.0;
        std::array<double, 3> optimal{};
        for (int i = 0; i < 3; ++i) {
            truth += integral(i, sh, false);
            optimal[i] = std::sqrt(std::max(0.0, length(i) * integral(i, sh, true)));
        }
        optimal = normalized(optimal);
        std::cout << "shadow=" << s << " truth=" << truth << " oracle_p="
                  << optimal[0] << "/" << optimal[1] << "/" << optimal[2] << "\n";
        for (int budget : {2048, 8192}) for (int method = 0; method < 6; ++method) {
            const int n = budget - 3 * pilotCounts[method];
            Stats errors, squares, predicted, production;
            for (int t = 0; t < trials; ++t) {
                const std::uint64_t seed = 10300000000ULL + s * 10000000ULL
                    + static_cast<std::uint64_t>(budget) * 100000ULL + method * 1000ULL + t * 2ULL;
                std::array<double, 3> p;
                if (method < 2) p = areaProb(method == 1);
                else if (method == 2) p = optimal;
                else p = pilotProb(sh, pilotCounts[method], seed);
                std::mt19937_64 rng(seed + 1);
                Stats values;
                for (int j = 0; j < n; ++j) values.add(sample(rng, sh, p));
                const double error = values.mean - truth;
                const double pv = variance(sh, p, truth) / n;
                errors.add(error); squares.add(error * error);
                predicted.add(pv); production.add(values.variance() / n);
                raw << s << ',' << budget << ',' << names[method] << ',' << t << ','
                    << p[0] << ',' << p[1] << ',' << p[2] << ',' << values.mean << ','
                    << pv << ',' << values.variance() / n << ',' << budget << '\n';
            }
            const double mseSe = squares.se();
            std::cout << "budget=" << budget << " method=" << names[method] << " production=" << n
                      << " pilot_calls=" << 3 * pilotCounts[method] << " bias=" << errors.mean
                      << " bias_se=" << errors.se() << " rmse=" << std::sqrt(squares.mean)
                      << " rmse_approx95=[" << std::sqrt(std::max(0.0, squares.mean - 1.96 * mseSe))
                      << "," << std::sqrt(squares.mean + 1.96 * mseSe) << "]"
                      << " empirical_var=" << errors.variance() << " predicted_var=" << predicted.mean
                      << " estimated_var=" << production.mean << "\n";
        }
    }
}
