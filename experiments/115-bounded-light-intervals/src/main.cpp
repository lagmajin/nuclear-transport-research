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

struct Interval { double lo, hi; };
static Interval interval(double mean, double radius, double range) {
    return {std::max(0.0, mean - radius), std::min(range, mean + radius)};
}
// Cornish-Fisher expansion of the 0.975 Student quantile, through order 1/df^3.
static double t975(int df) {
    const double z = 1.959963984540054, d = df;
    const double z2 = z*z, z3 = z*z2, z5 = z3*z2, z7 = z5*z2;
    return z + (z3+z)/(4*d) + (5*z5+16*z3+3*z)/(96*d*d)
             + (3*z7+19*z5+17*z3-15*z)/(384*d*d*d);
}
static Interval wilson(int count, int n) {
    const double z = 1.959963984540054, zz = z*z, p = static_cast<double>(count)/n;
    const double center = (p + zz/(2*n))/(1+zz/n);
    const double half = z*std::sqrt(p*(1-p)/n+zz/(4.0*n*n))/(1+zz/n);
    return {center-half,center+half};
}
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,5> disks = {{{0,0,0},{0.3,0.1,0.7},{0,0,1.7},
                                           {0,0,1.82},{0,0,1.85}}};
    constexpr std::array<int,4> budgets = {32,128,512,2048};
    constexpr int trials = 2000;
    constexpr double delta = 0.05, z = 1.959963984540054;
    // h^2 / (pi (h^2+x^2+y^2)^2) <= 1/(pi*h^2).
    constexpr double range = (rect.x1-rect.x0)*(rect.y1-rect.y0)/(pi*h*h);
    std::ofstream raw("experiments/115-bounded-light-intervals/results/exp115-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "shadow,n,trial,hits,mean,sample_variance,reference,normal_lo,normal_hi,t_lo,t_hi,hoeffding_lo,hoeffding_hi,bernstein_lo,bernstein_hi\n";
    std::cout << std::setprecision(9)
              << "Exp115 bounded area-light intervals\n"
              << "trials=" << trials << " delta=" << delta << " range=" << range << "\n";
    for (int sh = 0; sh < static_cast<int>(disks.size()); ++sh) {
        const auto disk = disks[sh];
        const double truth = reference(rect,disk,1e-12);
        const double refDiff = std::fabs(truth-reference(rect,disk,1e-9));
        std::cout << "\nshadow=" << sh << " radius=" << disk.r
                  << " reference=" << truth << " reference_tolerance_diff=" << refDiff << "\n";
        std::array<std::array<int,4>,4> covered{};
        std::array<std::array<double,4>,4> widths{};
        std::array<int,4> zero{};
        std::array<double,4> sumHits{};
        for (int trial = 0; trial < trials; ++trial) {
            std::mt19937_64 rng(115000000ULL + static_cast<std::uint64_t>(sh)*100000ULL + trial);
            Stats stats;
            int hits = 0, b = 0;
            for (int n = 1; n <= budgets.back(); ++n) {
                const double x = integrand(rect,disk,uniform(rng),uniform(rng));
                stats.add(x);
                hits += x > 0;
                if (n != budgets[b]) continue;
                const double s2 = std::max(0.0,stats.variance());
                const double se = std::sqrt(s2/n);
                const double hoeffding = range*std::sqrt(std::log(2/delta)/(2*n));
                // Two one-sided empirical Bernstein bounds, each with failure delta/2.
                const double logTerm = std::log(4/delta);
                const double bernstein = std::sqrt(2*s2*logTerm/n) + 7*range*logTerm/(3*(n-1));
                const std::array<Interval,4> ci = {
                    interval(stats.mean,z*se,range), interval(stats.mean,t975(n-1)*se,range),
                    interval(stats.mean,hoeffding,range), interval(stats.mean,bernstein,range)
                };
                zero[b] += hits == 0;
                sumHits[b] += hits;
                for (int m = 0; m < 4; ++m) {
                    covered[b][m] += ci[m].lo <= truth && truth <= ci[m].hi;
                    widths[b][m] += ci[m].hi-ci[m].lo;
                }
                raw << sh << ',' << n << ',' << trial << ',' << hits << ',' << stats.mean << ','
                    << s2 << ',' << truth;
                for (const auto& c : ci) raw << ',' << c.lo << ',' << c.hi;
                raw << '\n';
                ++b;
                if (b == static_cast<int>(budgets.size())) break;
            }
        }
        const char* names[] = {"normal","t","hoeffding","empirical_bernstein"};
        for (int b = 0; b < static_cast<int>(budgets.size()); ++b) {
            std::cout << "n=" << budgets[b] << " zero_hits=" << zero[b] << "/" << trials
                      << " mean_hits=" << sumHits[b]/trials << "\n";
            for (int m = 0; m < 4; ++m) {
                const auto w = wilson(covered[b][m],trials);
                std::cout << " " << names[m] << " coverage=" << covered[b][m] << "/" << trials
                          << " Wilson95=[" << w.lo << ',' << w.hi << "] mean_width="
                          << widths[b][m]/trials << "\n";
            }
        }
    }
}
