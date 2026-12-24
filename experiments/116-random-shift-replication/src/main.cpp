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

static double integrand(Rect r, Disk d, double u, double v) {
    const double x = r.x0 + (r.x1-r.x0)*u, y = r.y0 + (r.y1-r.y0)*v;
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y) < d.r*d.r) return 0;
    const double a = h*h+x*x+y*y;
    return (r.x1-r.x0)*(r.y1-r.y0)*h*h/(pi*a*a);
}
static double batch(std::mt19937_64& rng, Rect r, Disk d, int n, int method) {
    double sum = 0;
    const int side = static_cast<int>(std::sqrt(n));
    const int g = static_cast<int>(0.6180339887498948*n) | 1;
    const double shiftU = uniform(rng), shiftV = uniform(rng);
    for (int i=0; i<n; ++i) {
        double u=0, v=0;
        if (method == 0) { u=uniform(rng); v=uniform(rng); }
        else if (method == 1) {
            u=(i%side+uniform(rng))/side; v=(i/side+uniform(rng))/side;
        } else {
            u=std::fmod(static_cast<double>(i)/n+shiftU,1.0);
            v=std::fmod(static_cast<double>((i*g)%n)/n+shiftV,1.0);
        }
        sum += integrand(r,d,u,v);
    }
    return sum/n;
}
int main() {
    constexpr Rect r{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,3> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7}}};
    constexpr std::array<int,5> groups={2,4,8,16,32};
    constexpr std::array<double,5> tcrit={12.706204736,3.182446305,2.364624251,2.131449546,2.039513446};
    constexpr int trials=400;
    std::ofstream raw("experiments/116-random-shift-replication/results/exp116-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,budget,groups,method,trial,estimate,variance,reference\n";
    std::cout << std::setprecision(9) << "Exp116 replication of randomized area quadrature\n";
    for (int d=0; d<3; ++d) {
        const double truth=reference(r,disks[d],1e-12);
        for (int n : {128,512,2048}) for (int k=0; k<5; ++k) for (int method : {0,2}) {
            const int g=groups[k];
            Stats errors; double predicted=0; int covered=0;
            for (int t=0; t<trials; ++t) {
                std::mt19937_64 rng(116000000ULL+d*10000000ULL+n*1000ULL+k*800ULL+(method==0 ? 0 : 400)+t);
                Stats blocks;
                for (int b=0; b<g; ++b) blocks.add(batch(rng,r,disks[d],n/g,method));
                const double v=blocks.variance()/g, error=blocks.mean-truth;
                errors.add(error); predicted+=v;
                if (std::fabs(error)<=tcrit[k]*std::sqrt(v)) ++covered;
                raw << d << ',' << n << ',' << g << ',' << method << ',' << t << ','
                    << blocks.mean << ',' << v << ',' << truth << '\n';
            }
            std::cout << "shadow=" << d << " n=" << n << " groups=" << g << " method="
                      << (method==0 ? "iid" : "shift_lattice")
                      << " rmse=" << std::sqrt(errors.variance()*(trials-1)/trials+errors.mean*errors.mean)
                      << " rms_se=" << std::sqrt(predicted/trials) << " coverage_t=" << covered << "/" << trials << "\n";
        }
    }
}
