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

static double lattice(Rect r, Disk d, int n, int g, double shiftU, double shiftV) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        const double u = std::fmod(static_cast<double>(i) / n + shiftU, 1.0);
        const double v = std::fmod(static_cast<double>((i*g)%n) / n + shiftV, 1.0);
        sum += integrand(r,d,u,v);
    }
    return sum / n;
}
struct Summary {
    Stats errors, squares, variances, coverageDifference;
    int covered = 0;
};
int main() {
    constexpr Rect r{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,3> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7}}};
    constexpr int trials=1000, groups=8;
    constexpr double tCritical=2.364624251;
    const char* names[]={"g1","g3","golden_odd","random_odd"};
    std::ofstream raw("experiments/117-lattice-generator-sensitivity/results/exp117-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"shadow,group_size,method,trial,estimate,variance,reference,covered,generators\n";
    std::cout<<std::setprecision(10)<<"Exp117 generator sensitivity, groups="<<groups<<" trials="<<trials<<"\n";
    for (int sh=0; sh<3; ++sh) {
        const double truth=reference(r,disks[sh],1e-12);
        const double diff=std::fabs(truth-reference(r,disks[sh],1e-9));
        std::cout<<"shadow="<<sh<<" reference="<<truth<<" reference_difference="<<diff<<"\n";
        for (int n:{16,64,256}) {
            std::array<Summary,4> summaries;
            const int golden=static_cast<int>(0.6180339887498948*n)|1;
            for (int t=0; t<trials; ++t) {
                const std::uint64_t seed=11700000000ULL+sh*1000000ULL+n*1000ULL+t;
                std::mt19937_64 shifts(seed), generators(seed ^ 0x9e3779b97f4a7c15ULL);
                std::uniform_int_distribution<int> oddIndex(0,n/2-1);
                std::array<Stats,4> blocks;
                std::array<std::array<int,groups>,4> gs{};
                for (int b=0; b<groups; ++b) {
                    const double u=uniform(shifts), v=uniform(shifts);
                    const std::array<int,4> gen={1,3,golden,2*oddIndex(generators)+1};
                    for (int m=0; m<4; ++m) {
                        gs[m][b]=gen[m];
                        blocks[m].add(lattice(r,disks[sh],n,gen[m],u,v));
                    }
                }
                const double goldError=blocks[2].mean-truth;
                const bool goldCovered=std::fabs(goldError)<=tCritical*std::sqrt(blocks[2].variance()/groups);
                for (int m=0; m<4; ++m) {
                    const double variance=blocks[m].variance()/groups;
                    const double error=blocks[m].mean-truth;
                    const bool covered=std::fabs(error)<=tCritical*std::sqrt(variance);
                    auto& s=summaries[m];
                    s.errors.add(error); s.squares.add(error*error); s.variances.add(variance);
                    s.covered+=covered;
                    s.coverageDifference.add(static_cast<double>(covered)-static_cast<double>(goldCovered));
                    raw<<sh<<','<<n<<','<<names[m]<<','<<t<<','<<blocks[m].mean<<','<<variance
                       <<','<<truth<<','<<covered<<',';
                    for (int b=0;b<groups;++b) { if (b) raw<<':'; raw<<gs[m][b]; }
                    raw<<'\n';
                }
            }
            for (int m=0;m<4;++m) {
                const auto& s=summaries[m];
                const double p=static_cast<double>(s.covered)/trials, z2=1.96*1.96;
                const double center=(p+z2/(2*trials))/(1+z2/trials);
                const double half=1.96*std::sqrt(p*(1-p)/trials+z2/(4.0*trials*trials))/(1+z2/trials);
                const double mseSe=std::sqrt(s.squares.variance()/trials);
                std::cout<<"group_size="<<n<<" groups="<<groups<<" method="<<names[m]
                         <<" golden_g="<<golden<<" bias="<<s.errors.mean
                         <<" bias_se="<<std::sqrt(s.errors.variance()/trials)
                         <<" rmse="<<std::sqrt(s.squares.mean)
                         <<" rmse_approx95=["<<std::sqrt(std::max(0.0,s.squares.mean-1.96*mseSe))
                         <<","<<std::sqrt(s.squares.mean+1.96*mseSe)<<"]"
                         <<" rms_se="<<std::sqrt(s.variances.mean)<<" coverage_t="<<s.covered<<"/"<<trials
                         <<" wilson95=["<<center-half<<","<<center+half<<"]"
                         <<" paired_coverage_diff_vs_golden="<<s.coverageDifference.mean
                         <<" paired_diff_se="<<std::sqrt(s.coverageDifference.variance()/trials)<<"\n";
            }
        }
    }
}
