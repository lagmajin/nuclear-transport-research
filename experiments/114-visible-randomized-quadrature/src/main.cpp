#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>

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

struct Interval { double a, b; };
struct Mapping {
    Rect rect;
    Disk disk;
    std::vector<Interval> xs;
    double widthX = 0.0;
};
struct Slice {
    double lowEnd, highStart, lowLength, highLength;
};
static Slice visibleSlice(Rect r, Disk d, double x) {
    if (d.r > 0.0 && std::fabs(x-d.x) < d.r) {
        const double dy = std::sqrt(std::max(0.0,d.r*d.r-(x-d.x)*(x-d.x)));
        const double lo=std::max(r.y0,d.y-dy), hi=std::min(r.y1,d.y+dy);
        if (hi>lo) return {lo,hi,std::max(0.0,lo-r.y0),std::max(0.0,r.y1-hi)};
    }
    return {r.y1,r.y1,r.y1-r.y0,0.0};
}
static Mapping makeMapping(Rect r, Disk d) {
    Mapping m{r,d,{},0.0};
    std::vector<double> cuts={r.x0,r.x1};
    const auto cut=[&](double x) { if (x>r.x0 && x<r.x1) cuts.push_back(x); };
    if (d.r>0.0) {
        cut(d.x-d.r); cut(d.x+d.r);
        for (double y : {r.y0,r.y1}) {
            const double dy=y-d.y;
            if (std::fabs(dy)<d.r) {
                const double dx=std::sqrt(d.r*d.r-dy*dy);
                cut(d.x-dx); cut(d.x+dx);
            }
        }
    }
    std::sort(cuts.begin(),cuts.end());
    for (size_t i=1; i<cuts.size(); ++i) {
        const double a=cuts[i-1], b=cuts[i];
        const Slice s=visibleSlice(r,d,0.5*(a+b));
        if (b>a && s.lowLength+s.highLength>0.0) {
            m.xs.push_back({a,b}); m.widthX+=b-a;
        }
    }
    return m;
}
static double kernel(double x, double y) {
    const double a=h*h+x*x+y*y;
    return h*h/(pi*a*a);
}
static double rawValue(Rect r, Disk d, double u, double v) {
    const double x=r.x0+(r.x1-r.x0)*u, y=r.y0+(r.y1-r.y0)*v;
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y)<d.r*d.r) return 0.0;
    return (r.x1-r.x0)*(r.y1-r.y0)*kernel(x,y);
}
static double mappedValue(const Mapping& m, double u, double v) {
    if (m.widthX<=0.0) return 0.0;
    double t=u*m.widthX, x=m.xs.back().b;
    for (const Interval& span : m.xs) {
        const double w=span.b-span.a;
        if (t<w) { x=span.a+t; break; }
        t-=w;
    }
    const Slice s=visibleSlice(m.rect,m.disk,x);
    const double width=s.lowLength+s.highLength;
    if (width<=0.0) return 0.0;
    const double sy=v*width;
    const double y=sy<s.lowLength ? m.rect.y0+sy : s.highStart+(sy-s.lowLength);
    return m.widthX*width*kernel(x,y);
}
static double batch(std::mt19937_64& rng, const Mapping& m, int n, int method) {
    const bool mapped=method>=3;
    const int sequence=method%3;
    const int side=static_cast<int>(std::sqrt(n));
    const int generator=static_cast<int>(0.6180339887498948*n)|1;
    const double shiftU=uniform(rng), shiftV=uniform(rng);
    double sum=0.0;
    for (int i=0; i<n; ++i) {
        double u=0.0,v=0.0;
        if (sequence==0) { u=uniform(rng); v=uniform(rng); }
        else if (sequence==1) {
            u=(i%side+uniform(rng))/side; v=(i/side+uniform(rng))/side;
        } else {
            u=std::fmod(static_cast<double>(i)/n+shiftU,1.0);
            v=std::fmod(static_cast<double>((i*generator)%n)/n+shiftV,1.0);
        }
        sum+=mapped ? mappedValue(m,u,v) : rawValue(m.rect,m.disk,u,v);
    }
    return sum/n;
}
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,3> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7}}};
    constexpr int trials=400, groups=8;
    constexpr const char* names[]={"raw_iid","raw_jitter","raw_lattice",
                                   "visible_iid","visible_jitter","visible_lattice"};
    std::ofstream raw("experiments/114-visible-randomized-quadrature/results/exp114-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "shadow,n,method,trial,estimate,variance,reference,elapsed_us\n";
    std::cout << std::setprecision(10) << "Exp114 visible randomized quadrature\n";
    for (size_t d=0; d<disks.size(); ++d) {
        const double truth=reference(rect,disks[d],1e-12);
        const double refDiff=std::fabs(truth-reference(rect,disks[d],1e-9));
        const auto start=std::chrono::steady_clock::now();
        const Mapping mapping=makeMapping(rect,disks[d]);
        const double setupUs=std::chrono::duration<double,std::micro>(
            std::chrono::steady_clock::now()-start).count();
        std::cout << "\nshadow=" << d << " reference=" << truth << " ref_diff=" << refDiff
                  << " x_width=" << mapping.widthX << " intervals=" << mapping.xs.size()
                  << " setup_us=" << setupUs << "\n";
        for (int n : {128,512,2048}) for (int method=0; method<6; ++method) {
            Stats errors;
            double predicted=0.0, elapsed=0.0;
            int normal=0, student=0;
            for (int trial=0; trial<trials; ++trial) {
                const int sequence=method%3;
                std::mt19937_64 rng(114000000ULL+d*10000000ULL+n*10000ULL+sequence*1000ULL+trial);
                const auto t=std::chrono::steady_clock::now();
                Stats batches;
                for (int b=0; b<groups; ++b) batches.add(batch(rng,mapping,n/groups,method));
                const double us=std::chrono::duration<double,std::micro>(
                    std::chrono::steady_clock::now()-t).count();
                const double variance=batches.variance()/groups, error=batches.mean-truth;
                errors.add(error); predicted+=variance; elapsed+=us;
                normal+=std::fabs(error)<=1.96*std::sqrt(variance);
                student+=std::fabs(error)<=2.364624251*std::sqrt(variance);
                raw << d << ',' << n << ',' << names[method] << ',' << trial << ',' << batches.mean
                    << ',' << variance << ',' << truth << ',' << us << '\n';
            }
            const double rmse=std::sqrt(errors.variance()*(trials-1)/trials+errors.mean*errors.mean);
            std::cout << "n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " rmse=" << rmse << " rms_se=" << std::sqrt(predicted/trials)
                      << " coverage_normal=" << normal << "/" << trials
                      << " coverage_t7=" << student << "/" << trials
                      << " mean_us=" << elapsed/trials << "\n";
        }
    }
}
