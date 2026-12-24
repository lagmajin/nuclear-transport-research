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
static Interval clip(double mean,double rad,double upper) {
    return {std::max(0.0,mean-rad),std::min(upper,mean+rad)};
}
struct Result {
    int n=0;
    double mean=0, radius=0;
    Interval ci{0,0};
    bool forced=false;
};
static double radius(int method,int n,double var,double range,double delta) {
    if (method==0) return 1.959963984540054*std::sqrt(std::max(0.0,var)/n);
    if (method==1) return range*std::sqrt(std::log(2/delta)/(2*n));
    const double l=std::log(4/delta);
    return std::sqrt(2*std::max(0.0,var)*l/n)+7*range*l/(3*(n-1));
}
struct Summary {
    int count=0,covered=0,within=0,forced=0;
    double error=0,error2=0,width=0,n=0;
    std::vector<int> stops;
    Summary():stops(11,0) {}
    void add(const Result& r,double truth,double eps) {
        ++count;
        covered+=r.ci.lo<=truth && truth<=r.ci.hi;
        const double e=r.mean-truth;
        within+=std::fabs(e)<=eps; forced+=r.forced;
        error+=e; error2+=e*e; width+=r.ci.hi-r.ci.lo; n+=r.n;
        ++stops[(static_cast<int>(std::log2(r.n))-5)];
    }
};
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,5> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7},
                                        {0,0,1.82},{0,0,1.85}}};
    constexpr double delta=0.05,eps=0.01;
    constexpr double range=(rect.x1-rect.x0)*(rect.y1-rect.y0)/(pi*h*h);
    constexpr int trials=1000,first=32,last=32768,checks=11;
    const char* names[]={"normal_stop","hoeffding_stop","bernstein_stop",
                         "normal_fixed","hoeffding_fixed","bernstein_fixed"};
    std::ofstream raw("experiments/122-optional-light-stopping/results/exp122-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17);
    raw<<"shadow,trial,method,n,mean,radius,lo,hi,reference,forced\n";
    std::cout<<std::setprecision(9)<<"Exp122 optional stopping for bounded light samples\n"
             <<"trials="<<trials<<" delta="<<delta<<" epsilon="<<eps<<" range="<<range
             <<" checkpoints="<<checks<<"\n";
    for (int sh=0;sh<static_cast<int>(disks.size());++sh) {
        const auto disk=disks[sh];
        const double truth=reference(rect,disk,1e-12);
        const double refDiff=std::fabs(truth-reference(rect,disk,1e-9));
        std::array<Summary,6> sums;
        for (int t=0;t<trials;++t) {
            std::mt19937_64 rng(122000000ULL+sh*10000ULL+t);
            Stats st;
            std::array<Result,6> result;
            std::array<bool,3> done{};
            int n=0;
            for (int k=0;k<checks;++k) {
                const int target=first*(1<<k);
                for (;n<target;++n) st.add(integrand(rect,disk,uniform(rng),uniform(rng)));
                const double dk=delta/((k+1.0)*(k+2.0));
                for (int m=0;m<3;++m) if (!done[m]) {
                    const double rad=radius(m,n,st.variance(),range,m==0?delta:dk);
                    if (rad<=eps || n==last) {
                        result[m]={n,st.mean,rad,clip(st.mean,rad,range),rad>eps};
                        done[m]=true;
                    }
                }
            }
            for (int m=0;m<3;++m) {
                const double rad=radius(m,last,st.variance(),range,delta);
                result[m+3]={last,st.mean,rad,clip(st.mean,rad,range),false};
            }
            for (int m=0;m<6;++m) {
                const auto& r=result[m];
                sums[m].add(r,truth,eps);
                raw<<sh<<','<<t<<','<<names[m]<<','<<r.n<<','<<r.mean<<','<<r.radius<<','
                   <<r.ci.lo<<','<<r.ci.hi<<','<<truth<<','<<r.forced<<'\n';
            }
        }
        std::cout<<"\nshadow="<<sh<<" radius="<<disk.r<<" reference="<<truth
                 <<" ref_diff="<<refDiff<<"\n";
        for (int m=0;m<6;++m) {
            const auto& a=sums[m];
            std::cout<<names[m]<<" coverage="<<a.covered<<'/'<<trials
                     <<" mean_n="<<a.n/trials<<" bias="<<a.error/trials
                     <<" rmse="<<std::sqrt(a.error2/trials)<<" mean_width="<<a.width/trials
                     <<" within_eps="<<a.within<<'/'<<trials<<" forced="<<a.forced
                     <<" stops=";
            for (int k=0;k<checks;++k) std::cout<<(k?"/":"")<<a.stops[k];
            std::cout<<"\n";
        }
    }
}
