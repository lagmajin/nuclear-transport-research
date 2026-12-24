#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

constexpr double pi = 3.14159265358979323846;
constexpr double h = 2.0;
struct Rect { double x0, x1, y0, y1; };
// Disk projected from the halfway plane onto the light plane.
struct Disk { double x, y, r; };
constexpr std::array<Disk, 3> shadows = {{{0, 0, 0}, {0.3, 0.1, 0.7}, {0, 0, 1.7}}};
struct Stats {
    int n = 0;
    double mean = 0, m2 = 0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0; }
};
static double uniform(std::mt19937_64& rng) {
    return (static_cast<double>(rng() >> 12) + 0.5) / 4503599627370496.0;
}
// Integrate h^2 / (pi (h^2+x^2+y^2)^2) in y.
static double primitive(double a, double y) {
    return h * h / pi * (y / (2 * a * (a + y * y)) +
           std::atan(y / std::sqrt(a)) / (2 * a * std::sqrt(a)));
}
static double slice(double x, Rect r, Disk d) {
    const double a = h * h + x * x;
    double v = primitive(a, r.y1) - primitive(a, r.y0);
    const double dx = x - d.x;
    if (d.r > 0 && std::fabs(dx) < d.r) {
        const double dy = std::sqrt(std::max(0.0, d.r * d.r - dx * dx));
        const double lo = std::max(r.y0, d.y - dy), hi = std::min(r.y1, d.y + dy);
        if (hi > lo) v -= primitive(a, hi) - primitive(a, lo);
    }
    return v;
}
static double integrate(Rect r, Disk d, double a, double b, double fa, double fm,
                        double fb, double whole, double tol, int depth) {
    const double m = (a + b) / 2, l = (a + m) / 2, u = (m + b) / 2;
    const double fl = slice(l, r, d), fu = slice(u, r, d);
    const double left = (m - a) * (fa + 4 * fl + fm) / 6;
    const double right = (b - m) * (fm + 4 * fu + fb) / 6;
    const double delta = left + right - whole;
    if (depth == 0 || std::fabs(delta) <= 15 * tol) return left + right + delta / 15;
    return integrate(r, d, a, m, fa, fl, fm, left, tol / 2, depth - 1) +
           integrate(r, d, m, b, fm, fu, fb, right, tol / 2, depth - 1);
}
static double reference(Rect r, Disk d, double tol) {
    std::vector<double> cuts = {r.x0, r.x1};
    auto cut = [&](double x) { if (x > r.x0 && x < r.x1) cuts.push_back(x); };
    if (d.r > 0) {
        cut(d.x - d.r); cut(d.x + d.r);
        for (double y : {r.y0, r.y1}) {
            const double dy = y - d.y;
            if (std::fabs(dy) < d.r) {
                const double dx = std::sqrt(d.r * d.r - dy * dy);
                cut(d.x - dx); cut(d.x + dx);
            }
        }
    }
    std::sort(cuts.begin(), cuts.end());
    double sum = 0;
    for (size_t i = 1; i < cuts.size(); ++i) {
        const double a = cuts[i - 1], b = cuts[i], m = (a + b) / 2;
        const double fa = slice(a, r, d), fm = slice(m, r, d), fb = slice(b, r, d);
        sum += integrate(r, d, a, b, fa, fm, fb, (b - a) * (fa + 4 * fm + fb) / 6,
                         tol / cuts.size(), 24);
    }
    return sum;
}

struct Light { Rect rect; double radiance; };
constexpr std::array<Light, 3> lights = {{{{-3.1,-1.7,-0.7,0.7},0.5},
                                          {{-0.65,0.65,-0.7,0.7},4.0},
                                          {{1.4,3.4,-0.7,0.7},1.2}}};
static double area(Rect r) { return (r.x1 - r.x0) * (r.y1 - r.y0); }
static double probability(int j, bool power) {
    double total = 0;
    for (const auto& l : lights) total += area(l.rect) * (power ? l.radiance : 1);
    return area(lights[j].rect) * (power ? lights[j].radiance : 1) / total;
}
static std::array<double, 2> sampleArea(std::mt19937_64& rng, bool power) {
    const double u = uniform(rng);
    double sum = 0;
    int j = 2;
    for (int i = 0; i < 3; ++i) {
        sum += probability(i, power);
        if (u < sum) { j = i; break; }
    }
    const Rect r = lights[j].rect;
    return {r.x0 + uniform(rng) * (r.x1 - r.x0),
            r.y0 + uniform(rng) * (r.y1 - r.y0)};
}
static std::array<double, 2> sampleCos(std::mt19937_64& rng) {
    const double u = uniform(rng), phi = 2 * pi * uniform(rng);
    const double scale = h * std::sqrt(u / (1 - u));
    return {scale * std::cos(phi), scale * std::sin(phi)};
}
static double evaluate(std::array<double, 2> xy, Disk d, int method, int& checks) {
    const double x = xy[0], y = xy[1];
    int j = -1;
    for (int i = 0; i < 3; ++i) {
        const Rect r = lights[i].rect;
        if (x >= r.x0 && x <= r.x1 && y >= r.y0 && y <= r.y1) { j = i; break; }
    }
    if (j < 0) return 0;
    ++checks;
    if ((x-d.x)*(x-d.x) + (y-d.y)*(y-d.y) < d.r*d.r) return 0;
    const double a = h*h + x*x + y*y;
    const double qc = h*h / (pi*a*a);
    const bool power = method != 1 && method != 5;
    const double qa = probability(j, power) / area(lights[j].rect);
    const double q = method == 0 ? qc : (method <= 2 ? qa : (qc+qa)/2);
    return lights[j].radiance * qc / q;
}
int main() {
    constexpr int trials = 400;
    const char* names[] = {"cosine", "area_uniform", "area_power", "mix_power",
                           "fixed_power", "fixed_uniform"};
    std::ofstream raw("experiments/108-3d-multiple-light-mis/results/exp108-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,n,method,trial,estimate,variance,reference,visibility_checks\n";
    std::cout << std::setprecision(10) << "Exp108 3D multiple rectangular lights\n";
    for (int sh = 0; sh < 3; ++sh) {
        double truth = 0, refDiff = 0;
        for (const auto& l : lights) {
            const double v = reference(l.rect, shadows[sh], 1e-11);
            truth += l.radiance * v;
            refDiff += l.radiance * std::fabs(v - reference(l.rect, shadows[sh], 1e-8));
        }
        std::cout << "shadow=" << sh << " reference=" << truth
                  << " quadrature_difference_sum=" << refDiff << "\n";
        for (int n : {128, 1024}) for (int method = 0; method < 6; ++method) {
            Stats errors;
            double mse = 0, avgVar = 0, avgChecks = 0;
            int covered = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(108000000ULL + sh * 1000000ULL +
                                    n * 1000ULL + method * 400ULL + trial);
                Stats all, cosGroup, areaGroup;
                int checks = 0;
                for (int k = 0; k < n; ++k) {
                    bool cos = method == 0;
                    if (method == 3) cos = uniform(rng) < 0.5;
                    if (method == 4 || method == 5) cos = k < n/2;
                    const auto xy = cos ? sampleCos(rng) : sampleArea(rng, method != 1 && method != 5);
                    const double v = evaluate(xy, shadows[sh], method, checks);
                    all.add(v);
                    if (cos) cosGroup.add(v); else areaGroup.add(v);
                }
                const double variance = method >= 4 ?
                    0.25*(cosGroup.variance()/cosGroup.n + areaGroup.variance()/areaGroup.n) :
                    all.variance()/n;
                const double err = all.mean - truth;
                errors.add(err); mse += err*err; avgVar += variance; avgChecks += checks;
                covered += std::fabs(err) <= 1.96*std::sqrt(variance);
                raw << sh << ',' << n << ',' << names[method] << ',' << trial << ',' << all.mean
                    << ',' << variance << ',' << truth << ',' << checks << '\n';
            }
            std::cout << " n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " bias_se=" << std::sqrt(errors.variance()/trials)
                      << " rmse=" << std::sqrt(mse/trials) << " mean_var=" << avgVar/trials
                      << " mean_visibility_checks=" << avgChecks/trials
                      << " coverage=" << covered << "/" << trials << "\n";
        }
    }
}
