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
static double sample(std::mt19937_64& rng, Rect r, Disk d, bool cosine,
                     int method, int& visibilityChecks) {
    double x, y;
    if (cosine) {
        const double u = uniform(rng), phi = 2 * pi * uniform(rng);
        const double scale = h * std::sqrt(u / (1 - u));
        x = scale * std::cos(phi); y = scale * std::sin(phi);
    } else {
        x = r.x0 + uniform(rng) * (r.x1 - r.x0);
        y = r.y0 + uniform(rng) * (r.y1 - r.y0);
    }
    if (x < r.x0 || x > r.x1 || y < r.y0 || y > r.y1) return 0;
    ++visibilityChecks;
    if ((x - d.x) * (x - d.x) + (y - d.y) * (y - d.y) < d.r * d.r) return 0;
    const double a = h * h + x * x + y * y;
    const double qc = h * h / (pi * a * a);
    const double qa = 1 / ((r.x1 - r.x0) * (r.y1 - r.y0));
    const double q = method == 0 ? qc : (method == 1 ? qa : (qc + qa) / 2);
    return qc / q;
}
int main() {
    constexpr int trials = 500;
    const char* names[] = {"cosine", "area", "mixture", "fixed_mis"};
    std::ofstream raw("experiments/104-3d-area-light-mis/results/exp104-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "center,shadow,n,method,trial,estimate,variance,reference,visibility_checks\n";
    std::cout << std::setprecision(9) << "Exp104 3D rectangular area light, trials=" << trials << "\n";
    for (int center = 0; center < 2; ++center) for (int sh = 0; sh < 3; ++sh) {
        const double cx = center == 0 ? 0 : 2.2;
        const Rect r = {cx - 1, cx + 1, -0.7, 0.7};
        const double truth = reference(r, shadows[sh], 1e-11);
        const double refDiff = std::fabs(truth - reference(r, shadows[sh], 1e-8));
        std::cout << "center=" << center << " shadow=" << sh << " reference=" << truth
                  << " quadrature_difference=" << refDiff << "\n";
        for (int n : {64, 512}) for (int method = 0; method < 4; ++method) {
            Stats errors;
            double mse = 0, avgVar = 0, checks = 0;
            int covered = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(104000000ULL + center * 10000000ULL + sh * 1000000ULL +
                                    n * 1000ULL + method * 500ULL + trial);
                Stats all, cosGroup, areaGroup;
                int v = 0;
                for (int i = 0; i < n; ++i) {
                    bool cos = method == 0;
                    if (method == 2) cos = uniform(rng) < 0.5;
                    if (method == 3) cos = i < n / 2;
                    const double value = sample(rng, r, shadows[sh], cos, method, v);
                    all.add(value);
                    if (cos) cosGroup.add(value); else areaGroup.add(value);
                }
                const double variance = method == 3 ?
                    0.25 * (cosGroup.variance() / cosGroup.n + areaGroup.variance() / areaGroup.n) :
                    all.variance() / n;
                const double error = all.mean - truth;
                errors.add(error); mse += error * error; avgVar += variance; checks += v;
                covered += std::fabs(error) <= 1.96 * std::sqrt(variance);
                raw << center << ',' << sh << ',' << n << ',' << names[method] << ',' << trial << ','
                    << all.mean << ',' << variance << ',' << truth << ',' << v << '\n';
            }
            std::cout << " n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " bias_se=" << std::sqrt(errors.variance() / trials)
                      << " rmse=" << std::sqrt(mse / trials) << " mean_var=" << avgVar / trials
                      << " mean_visibility_checks=" << checks / trials
                      << " coverage=" << covered << "/" << trials << "\n";
        }
    }
}
