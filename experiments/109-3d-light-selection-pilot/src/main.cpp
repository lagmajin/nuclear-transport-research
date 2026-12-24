#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
    double se() const { return std::sqrt(variance() / n); }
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
// Integral of h^4 / (pi^2 (a+y^2)^4) in y.
static double primitiveSq(double a, double y) {
    const double d = a + y*y;
    double v = std::atan(y / std::sqrt(a)) / std::sqrt(a);
    for (int n = 2; n <= 4; ++n) {
        const double k = 2.0 * a * (n - 1);
        v = y / (k * std::pow(d, n - 1)) + (2.0*n - 3.0) * v / k;
    }
    return h*h*h*h / (pi*pi) * v;
}
static double sliceSq(double x, Rect r, Disk d) {
    const double a = h * h + x * x;
    double v = primitiveSq(a, r.y1) - primitiveSq(a, r.y0);
    const double dx = x - d.x;
    if (d.r > 0 && std::fabs(dx) < d.r) {
        const double dy = std::sqrt(std::max(0.0, d.r * d.r - dx * dx));
        const double lo = std::max(r.y0, d.y - dy), hi = std::min(r.y1, d.y + dy);
        if (hi > lo) v -= primitiveSq(a, hi) - primitiveSq(a, lo);
    }
    return v;
}
static double integrateSq(Rect r, Disk d, double a, double b, double fa, double fm,
                        double fb, double whole, double tol, int depth) {
    const double m = (a + b) / 2, l = (a + m) / 2, u = (m + b) / 2;
    const double fl = sliceSq(l, r, d), fu = sliceSq(u, r, d);
    const double left = (m - a) * (fa + 4 * fl + fm) / 6;
    const double right = (b - m) * (fm + 4 * fu + fb) / 6;
    const double delta = left + right - whole;
    if (depth == 0 || std::fabs(delta) <= 15 * tol) return left + right + delta / 15;
    return integrateSq(r, d, a, m, fa, fl, fm, left, tol / 2, depth - 1) +
           integrateSq(r, d, m, b, fm, fu, fb, right, tol / 2, depth - 1);
}
static double referenceSq(Rect r, Disk d, double tol) {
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
        const double fa = sliceSq(a, r, d), fm = sliceSq(m, r, d), fb = sliceSq(b, r, d);
        sum += integrateSq(r, d, a, b, fa, fm, fb, (b - a) * (fa + 4 * fm + fb) / 6,
                         tol / cuts.size(), 24);
    }
    return sum;
}


static bool covered(Rect r, Disk d) {
    if (d.r <= 0.0) return false;
    for (double x : {r.x0, r.x1}) for (double y : {r.y0, r.y1})
        if ((x-d.x)*(x-d.x) + (y-d.y)*(y-d.y) > d.r*d.r) return false;
    return true;
}
static double integrand(int i, double x, double y, Disk d) {
    if ((x-d.x)*(x-d.x) + (y-d.y)*(y-d.y) < d.r*d.r) return 0.0;
    const double a = h*h + x*x + y*y;
    return lights[i].radiance * h*h / (pi*a*a);
}
static std::array<double, 3> normalize(std::array<double, 3> p) {
    const double sum = p[0] + p[1] + p[2];
    if (!(sum > 0.0)) return {1.0/3, 1.0/3, 1.0/3};
    for (double& v : p) v /= sum;
    return p;
}
static std::array<double, 3> baseline(bool power) {
    std::array<double, 3> p{};
    for (int i = 0; i < 3; ++i) p[i] = area(lights[i].rect) * (power ? lights[i].radiance : 1.0);
    return normalize(p);
}
static std::array<double, 3> pilot(Disk d, int n, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::array<double, 3> p{};
    for (int i = 0; i < 3; ++i) {
        const Rect r = lights[i].rect;
        Stats sq;
        for (int k = 0; k < n; ++k) {
            const double x = r.x0 + (r.x1-r.x0)*uniform(rng);
            const double y = r.y0 + (r.y1-r.y0)*uniform(rng);
            const double f = integrand(i, x, y, d);
            sq.add(f*f);
        }
        p[i] = area(r)*std::sqrt(sq.mean);
    }
    p = normalize(p);
    const auto safe = baseline(false);
    for (int i = 0; i < 3; ++i) p[i] = 0.95*p[i] + 0.05*safe[i];
    return p;
}
static double draw(std::mt19937_64& rng, Disk d, const std::array<double, 3>& p) {
    const double u = uniform(rng);
    const int i = u < p[0] ? 0 : u < p[0]+p[1] ? 1 : 2;
    const Rect r = lights[i].rect;
    const double x = r.x0 + (r.x1-r.x0)*uniform(rng);
    const double y = r.y0 + (r.y1-r.y0)*uniform(rng);
    return area(r) * integrand(i, x, y, d) / p[i];
}
static double variance(const std::array<double, 3>& p, const std::array<double, 3>& second,
                       double truth) {
    double v = 0.0;
    for (int i = 0; i < 3; ++i) if (p[i] > 0.0) v += area(lights[i].rect)*second[i]/p[i];
    return std::max(0.0, v-truth*truth);
}
int main() {
    constexpr int trials = 300;
    constexpr const char* names[] = {"area", "power", "oracle", "pilot8", "pilot64", "pilot512"};
    constexpr int pilotN[] = {0,0,0,8,64,512};
    std::ofstream raw("experiments/109-3d-light-selection-pilot/results/exp109-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,budget,method,trial,p0,p1,p2,estimate,conditional_variance,sample_variance,pilot_checks,production_checks\n";
    std::cout << std::setprecision(10) << "Exp109 3D light selection, trials=" << trials << "\n";
    for (int sh = 0; sh < 3; ++sh) {
        const Disk d = shadows[sh];
        double truth = 0.0, diff = 0.0;
        std::array<double, 3> second{}, optimal{};
        for (int i = 0; i < 3; ++i) {
            const Rect r = lights[i].rect;
            if (covered(r, d)) continue;
            const double first = reference(r, d, 1e-11);
            const double sq = referenceSq(r, d, 1e-11);
            diff += lights[i].radiance * std::fabs(first-reference(r,d,1e-8));
            diff += lights[i].radiance*lights[i].radiance * std::fabs(sq-referenceSq(r,d,1e-8));
            truth += lights[i].radiance*first;
            second[i] = lights[i].radiance*lights[i].radiance*std::max(0.0,sq);
            optimal[i] = std::sqrt(area(r)*second[i]);
        }
        if (diff > 1e-7) return 1;
        optimal = normalize(optimal);
        std::cout << "shadow=" << sh << " truth=" << truth << " quadrature_difference=" << diff
                  << " oracle_p=" << optimal[0] << "/" << optimal[1] << "/" << optimal[2] << "\n";
        for (int i = 0; i < 3; ++i) std::cout << "  light=" << i << " integral_f2=" << second[i] << "\n";
        for (int budget : {2048,8192}) for (int method = 0; method < 6; ++method) {
            const int n = budget-3*pilotN[method];
            Stats errors, squares, predicted, estimated;
            for (int t = 0; t < trials; ++t) {
                const std::uint64_t seed = 10900000000ULL + sh*10000000ULL
                  + static_cast<std::uint64_t>(budget)*100000ULL + method*1000ULL + t*2ULL;
                const auto p = method == 0 ? baseline(false) : method == 1 ? baseline(true)
                             : method == 2 ? optimal : pilot(d,pilotN[method],seed);
                std::mt19937_64 rng(seed+1);
                Stats values;
                for (int k = 0; k < n; ++k) values.add(draw(rng,d,p));
                const double err = values.mean-truth, pv = variance(p,second,truth)/n;
                errors.add(err); squares.add(err*err); predicted.add(pv); estimated.add(values.variance()/n);
                raw << sh << ',' << budget << ',' << names[method] << ',' << t << ','
                    << p[0] << ',' << p[1] << ',' << p[2] << ',' << values.mean << ',' << pv << ','
                    << values.variance()/n << ',' << 3*pilotN[method] << ',' << n << '\n';
            }
            const double mseSe = squares.se();
            std::cout << "budget=" << budget << " method=" << names[method] << " pilot_checks="
                      << 3*pilotN[method] << " production=" << n << " bias=" << errors.mean
                      << " bias_se=" << errors.se() << " rmse=" << std::sqrt(squares.mean)
                      << " rmse_approx95=[" << std::sqrt(std::max(0.0,squares.mean-1.96*mseSe))
                      << "," << std::sqrt(squares.mean+1.96*mseSe) << "]"
                      << " empirical_var=" << errors.variance() << " predicted_var=" << predicted.mean
                      << " estimated_var=" << estimated.mean << "\n";
        }
    }
}
