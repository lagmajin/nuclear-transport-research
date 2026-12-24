#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

struct Scene {
    double lo = -1.5, hi = 1.5, height = 2.0;
    double cx = 0.15, cy = 1.0, radius = 0.23;

    // The receiver is (0,0) and the light is the segment (x,height).
    bool visible(double x) const {
        const double length2 = x * x + height * height;
        const double t = std::clamp((cx * x + cy * height) / length2, 0.0, 1.0);
        const double dx = t * x - cx, dy = t * height - cy;
        return dx * dx + dy * dy > radius * radius;
    }
    double kernel(double x) const {
        const double r2 = x * x + height * height;
        return 0.5 * height * height / (r2 * std::sqrt(r2));
    }
    double integrand(double x) const { return visible(x) ? kernel(x) : 0.0; }
    double primitive(double x) const { return 0.5 * x / std::sqrt(x * x + height * height); }

    std::array<double, 2> shadow() const {
        const double denom = cy * cy - radius * radius;
        const double mid = cx * height * cy;
        const double spread = height * radius * std::sqrt(cx * cx + cy * cy - radius * radius);
        return {(mid - spread) / denom, (mid + spread) / denom};
    }
};

static double simpsonKernel(const Scene& scene, double a, double b) {
    constexpr int n = 4096;
    if (b <= a) return 0.0;
    const double h = (b - a) / n;
    double sum = scene.kernel(a) + scene.kernel(b);
    for (int i = 1; i < n; ++i) sum += (i % 2 ? 4.0 : 2.0) * scene.kernel(a + i * h);
    return sum * h / 3.0;
}

struct Moments {
    int n = 0;
    double mean = 0.0, m2 = 0.0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0.0; }
    double se() const { return std::sqrt(variance() / n); }
};

static double integrate(const Scene& scene, int n, int method, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const double length = scene.hi - scene.lo;
    const double shift = method == 2 ? u(rng) : 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double position;
        if (method == 0) position = u(rng);
        else if (method == 1) position = (i + u(rng)) / n;
        else position = (i + shift) / n;
        sum += scene.integrand(scene.lo + length * position);
    }
    return length * sum / n;
}

int main() {
    constexpr int trials = 2000;
    const Scene scene;
    const auto shadow = scene.shadow();
    const double left = std::clamp(shadow[0], scene.lo, scene.hi);
    const double right = std::clamp(shadow[1], scene.lo, scene.hi);
    const double truth = scene.primitive(left) - scene.primitive(scene.lo)
                       + scene.primitive(scene.hi) - scene.primitive(right);
    const double quadrature = simpsonKernel(scene, scene.lo, left)
                            + simpsonKernel(scene, right, scene.hi);
    if (!(scene.cy > scene.radius && scene.cy + scene.radius < scene.height
          && scene.cy > scene.radius && left <= right && truth > 0.0)) return 1;
    if (std::fabs(truth - quadrature) > 1e-12) return 1;
    std::cout << std::setprecision(12) << "Exp101 2D area light, trials=" << trials
              << " shadow=[" << left << "," << right << "] analytic=" << truth
              << " split_simpson=" << quadrature << "\n";
    const char* names[] = {"iid", "stratified", "shifted_lattice"};
    for (int n : {8, 32, 128, 512}) {
        for (int method = 0; method < 3; ++method) {
            Moments errors, squared;
            for (int trial = 0; trial < trials; ++trial) {
                const std::uint64_t seed = 1010000000ULL + static_cast<std::uint64_t>(n) * 100000ULL
                                         + static_cast<std::uint64_t>(method) * 10000ULL + trial;
                const double estimate = integrate(scene, n, method, seed);
                const double error = estimate - truth;
                errors.add(error); squared.add(error * error);
                std::cout << "trial n=" << n << " method=" << names[method] << " index=" << trial
                          << " estimate=" << estimate << "\n";
            }
            const double mseSe = squared.se();
            std::cout << "summary n=" << n << " method=" << names[method]
                      << " bias=" << errors.mean << " bias_se=" << errors.se()
                      << " variance=" << errors.variance() << " rmse=" << std::sqrt(squared.mean)
                      << " rmse_approx95=[" << std::sqrt(std::max(0.0, squared.mean - 1.96 * mseSe))
                      << "," << std::sqrt(squared.mean + 1.96 * mseSe) << "]"
                      << " visibility_evaluations=" << n
                      << " uniform_draws=" << (method == 2 ? 1 : n) << "\n";
        }
    }
}
