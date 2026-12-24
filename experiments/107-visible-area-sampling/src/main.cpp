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

// Exact area of the disk clipped to the rectangle.
static double circlePrimitive(double x, double radius) {
    const double v = std::clamp(x, -radius, radius);
    return 0.5 * (v * std::sqrt(std::max(0.0, radius * radius - v * v))
                  + radius * radius * std::asin(std::clamp(v / radius, -1.0, 1.0)));
}
static double visibleArea(Rect r, Disk d) {
    const double area = (r.x1 - r.x0) * (r.y1 - r.y0);
    if (d.r <= 0.0) return area;
    bool covered = true;
    for (double x : {r.x0, r.x1}) for (double y : {r.y0, r.y1})
        covered = covered && ((x - d.x) * (x - d.x) + (y - d.y) * (y - d.y) <= d.r * d.r);
    if (covered) return 0.0;
    std::vector<double> cuts = {r.x0, r.x1};
    auto cut = [&](double x) { if (x > r.x0 && x < r.x1) cuts.push_back(x); };
    cut(d.x - d.r); cut(d.x + d.r);
    for (double y : {r.y0, r.y1}) {
        const double dy = y - d.y;
        if (std::fabs(dy) < d.r) {
            const double dx = std::sqrt(d.r * d.r - dy * dy);
            cut(d.x - dx); cut(d.x + dx);
        }
    }
    std::sort(cuts.begin(), cuts.end());
    double blocked = 0.0;
    for (size_t j = 1; j < cuts.size(); ++j) {
        const double a = cuts[j - 1], b = cuts[j], mid = (a + b) / 2;
        const double dx = mid - d.x;
        if (std::fabs(dx) >= d.r) continue;
        const double s = std::sqrt(std::max(0.0, d.r * d.r - dx * dx));
        const bool upperCircle = d.y + s < r.y1;
        const bool lowerCircle = d.y - s > r.y0;
        const double upper = upperCircle ? d.y + s : r.y1;
        const double lower = lowerCircle ? d.y - s : r.y0;
        if (upper <= lower) continue;
        const double constant = (upperCircle ? d.y : r.y1) - (lowerCircle ? d.y : r.y0);
        const double coeff = (upperCircle ? 1.0 : 0.0) + (lowerCircle ? 1.0 : 0.0);
        blocked += constant * (b - a) + coeff * (circlePrimitive(b - d.x, d.r)
                                               - circlePrimitive(a - d.x, d.r));
    }
    return std::clamp(area - blocked, 0.0, area);
}
static double midpointArea(Rect r, Disk d, int n) {
    const double dx = (r.x1 - r.x0) / n;
    double blocked = 0.0;
    for (int i = 0; i < n; ++i) {
        const double x = r.x0 + (i + 0.5) * dx, delta = x - d.x;
        if (d.r <= 0.0 || std::fabs(delta) >= d.r) continue;
        const double dy = std::sqrt(d.r * d.r - delta * delta);
        blocked += std::max(0.0, std::min(r.y1, d.y + dy) - std::max(r.y0, d.y - dy)) * dx;
    }
    return (r.x1 - r.x0) * (r.y1 - r.y0) - blocked;
}
static bool inside(Rect r, double x, double y) {
    return x >= r.x0 && x <= r.x1 && y >= r.y0 && y <= r.y1;
}
static bool visible(Disk d, double x, double y) {
    return (x - d.x) * (x - d.x) + (y - d.y) * (y - d.y) >= d.r * d.r;
}
struct Work {
    long long proposals = 0, visibility = 0, rejects = 0;
};
static void cosinePoint(std::mt19937_64& rng, double& x, double& y) {
    const double u = uniform(rng), phi = 2 * pi * uniform(rng);
    const double scale = h * std::sqrt(u / (1 - u));
    x = scale * std::cos(phi); y = scale * std::sin(phi);
}
static double draw(std::mt19937_64& rng, Rect r, Disk d, double av, int method, Work& work) {
    const double area = (r.x1 - r.x0) * (r.y1 - r.y0);
    const bool useCos = method == 0 || ((method == 2 || method == 4) && uniform(rng) < 0.5);
    const bool useVisible = !useCos && (method == 3 || method == 4);
    double x = 0.0, y = 0.0;
    if (useVisible && av == 0.0) return 0.0;
    do {
        ++work.proposals;
        if (useCos) cosinePoint(rng, x, y);
        else {
            x = r.x0 + uniform(rng) * (r.x1 - r.x0);
            y = r.y0 + uniform(rng) * (r.y1 - r.y0);
        }
        if (!inside(r, x, y)) return 0.0;
        ++work.visibility;
        if (visible(d, x, y)) break;
        if (!useVisible) return 0.0;
        ++work.rejects;
    } while (true);
    const double a = h * h + x * x + y * y;
    const double qc = h * h / (pi * a * a), qa = 1.0 / area;
    const double qv = av > 0.0 ? 1.0 / av : 0.0;
    const double q = method == 0 ? qc : method == 1 ? qa : method == 2 ? (qc + qa) / 2
                     : method == 3 ? qv : (qc + qv) / 2;
    return qc / q;
}
int main() {
    constexpr int trials = 500;
    const char* names[] = {"cosine", "area", "area_mis", "visible", "visible_mis"};
    std::ofstream raw("experiments/107-visible-area-sampling/results/exp107-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "center,shadow,n,method,trial,estimate,variance,reference,proposals,visibility,rejects\n";
    std::cout << std::setprecision(10) << "Exp107 visible area sampling, trials=" << trials << "\n";
    for (int center = 0; center < 2; ++center) for (int sh = 0; sh < 3; ++sh) {
        const double cx = center == 0 ? 0 : 2.2;
        const Rect r = {cx - 1, cx + 1, -0.7, 0.7};
        const Disk d = shadows[sh];
        const double av = visibleArea(r, d);
        const double truth = reference(r, d, 1e-11);
        const double refDiff = std::fabs(truth - reference(r, d, 1e-8));
        const double areaDiff = std::fabs(av - midpointArea(r, d, 400000));
        std::cout << "center=" << center << " shadow=" << sh << " visible_area=" << av
                  << " area_midpoint_difference=" << areaDiff << " reference=" << truth
                  << " quadrature_difference=" << refDiff << "\n";
        if (areaDiff > 1e-6 || refDiff > 1e-7 || (av == 0.0 && std::fabs(truth) > 1e-10)) return 1;
        for (int n : {64, 512}) for (int method = 0; method < 5; ++method) {
            Stats errors, squared, estimates;
            double proposals = 0.0, checks = 0.0, rejects = 0.0, avgVar = 0.0;
            int covered = 0;
            for (int trial = 0; trial < trials; ++trial) {
                std::mt19937_64 rng(1070000000ULL + center * 10000000ULL + sh * 1000000ULL
                                    + n * 1000ULL + method * 500ULL + trial);
                Work work;
                Stats values;
                for (int k = 0; k < n; ++k) values.add(draw(rng, r, d, av, method, work));
                const double error = values.mean - truth, var = values.variance() / n;
                errors.add(error); squared.add(error * error); estimates.add(values.mean);
                avgVar += var;
                covered += std::fabs(error) <= 1.96 * std::sqrt(var);
                proposals += static_cast<double>(work.proposals);
                checks += static_cast<double>(work.visibility);
                rejects += static_cast<double>(work.rejects);
                raw << center << ',' << sh << ',' << n << ',' << names[method] << ',' << trial << ','
                    << values.mean << ',' << var << ',' << truth << ',' << work.proposals << ','
                    << work.visibility << ',' << work.rejects << '\n';
            }
            std::cout << "n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " bias_se=" << std::sqrt(errors.variance() / trials)
                      << " rmse=" << std::sqrt(squared.mean) << " empirical_var=" << errors.variance()
                      << " mean_estimated_var=" << avgVar / trials << " mean_proposals=" << proposals / trials
                      << " mean_visibility=" << checks / trials << " mean_rejects=" << rejects / trials
                      << " coverage=" << covered << "/" << trials << "\n";
        }
    }
}
