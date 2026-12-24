#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

struct Light { double lo, hi, radiance; };
constexpr std::array<Light, 3> lights = {{{-3.0, -1.7, 0.5}, {-0.8, 0.3, 4.0}, {1.3, 3.5, 1.2}}};
constexpr double height = 2.0;

struct Shadow { double lo, hi; };
constexpr std::array<Shadow, 3> shadows = {{{0.0, 0.0}, {-0.5, 0.2}, {-2.0, 2.0}}};

struct Stats {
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

// Open interval: avoids infinite tangent at the hemisphere endpoints.
static double uniform(std::mt19937_64& rng) {
    return (static_cast<double>(rng() >> 12) + 0.5) / 4503599627370496.0;
}
static double cosinePdf(double x) {
    const double d = height * height + x * x;
    return height * height / (2.0 * d * std::sqrt(d));
}
static double integralPdf(double a, double b) {
    if (b <= a) return 0.0;
    auto t = [](double x) { return x / std::sqrt(height * height + x * x); };
    return (t(b) - t(a)) / 2.0;
}
static double reference(Shadow sh) {
    double v = 0.0;
    for (const auto& l : lights)
        v += l.radiance * (integralPdf(l.lo, l.hi) -
             integralPdf(std::max(l.lo, sh.lo), std::min(l.hi, sh.hi)));
    return v;
}
static double lightPdf(int i, bool power) {
    double total = 0.0;
    for (const auto& l : lights) total += (l.hi - l.lo) * (power ? l.radiance : 1.0);
    return (power ? lights[i].radiance : 1.0) / total;
}
static double areaSample(std::mt19937_64& rng, bool power) {
    const double u = uniform(rng);
    double acc = 0.0;
    int i = 2;
    for (int j = 0; j < 3; ++j) {
        acc += lightPdf(j, power) * (lights[j].hi - lights[j].lo);
        if (u < acc) { i = j; break; }
    }
    return lights[i].lo + uniform(rng) * (lights[i].hi - lights[i].lo);
}
static double cosineSample(std::mt19937_64& rng) {
    const double t = 2.0 * uniform(rng) - 1.0;
    return height * t / std::sqrt(1.0 - t * t);
}
// method: 0 cosine, 1 uniform area, 2 power area, 3/4 mixture, 5 fixed MIS.
static double score(double x, Shadow sh, int method) {
    int i = -1;
    for (int j = 0; j < 3; ++j)
        if (x >= lights[j].lo && x <= lights[j].hi) { i = j; break; }
    if (i < 0) return 0.0;
    const double pc = cosinePdf(x);
    const double pa = lightPdf(i, method >= 2 && method != 3);
    const double q = method == 0 ? pc : (method <= 2 ? pa : 0.5 * (pc + pa));
    if (x >= sh.lo && x <= sh.hi) return 0.0;
    return lights[i].radiance * pc / q;
}

int main() {
    constexpr int trials = 500;
    const char* names[] = {"cosine", "area_uniform", "area_power", "mix_uniform", "mix_power", "fixed_mis"};
    std::ofstream raw("experiments/102-multiple-area-lights/results/exp102-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,n,method,trial,estimate,variance,reference\n";
    std::cout << std::setprecision(9) << "Exp102 2D diffuse area lights, trials=" << trials << "\n";
    for (int sh = 0; sh < 3; ++sh) for (int n : {64, 512}) {
        const double truth = reference(shadows[sh]);
        for (int method = 0; method < 6; ++method) {
            Stats errors;
            double mse = 0.0, avgVar = 0.0;
            int covered = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(102000000ULL + sh * 1000000ULL + n * 1000ULL + method * 500ULL + trial);
                Stats all, cosGroup, areaGroup;
                for (int k = 0; k < n; ++k) {
                    bool useCos = method == 0;
                    if (method == 3 || method == 4) useCos = uniform(rng) < 0.5;
                    if (method == 5) useCos = k < n / 2;
                    const bool power = method == 2 || method == 4 || method == 5;
                    const double x = useCos ? cosineSample(rng) : areaSample(rng, power);
                    const double v = score(x, shadows[sh], method);
                    all.add(v);
                    if (useCos) cosGroup.add(v); else areaGroup.add(v);
                }
                const double estimate = all.mean;
                const double variance = method == 5 ?
                    0.25 * (cosGroup.variance() / cosGroup.n + areaGroup.variance() / areaGroup.n) :
                    all.variance() / n;
                const double error = estimate - truth;
                errors.add(error);
                mse += error * error;
                avgVar += variance;
                covered += std::fabs(error) <= 1.96 * std::sqrt(variance);
                raw << sh << ',' << n << ',' << names[method] << ',' << trial << ',' << estimate
                    << ',' << variance << ',' << truth << '\n';
            }
            std::cout << "shadow=" << sh << " n=" << n << " method=" << names[method]
                      << " truth=" << truth << " bias=" << errors.mean
                      << " bias_se=" << std::sqrt(errors.variance() / trials)
                      << " rmse=" << std::sqrt(mse / trials) << " mean_var=" << avgVar / trials
                      << " coverage=" << covered << "/" << trials << "\n";
        }
    }
}
