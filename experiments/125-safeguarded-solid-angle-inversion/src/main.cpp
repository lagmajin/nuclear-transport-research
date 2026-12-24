#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>
#include <cstdint>
#include <numeric>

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

static double corner(double x, double y) {
    return std::atan2(x*y,h*std::sqrt(h*h+x*x+y*y));
}
static double omega(Rect r) {
    return corner(r.x1,r.y1)-corner(r.x0,r.y1)-corner(r.x1,r.y0)+corner(r.x0,r.y0);
}

struct Inversion {
    double x=0.0;
    int cdf=0, derivative=0, fallbacks=0;
};
static double marginal(double x,Rect r) {
    const double a=h*h+x*x;
    return h/a*(r.y1/std::sqrt(a+r.y1*r.y1)-r.y0/std::sqrt(a+r.y0*r.y0));
}
static Inversion invert(Rect r,double om,double u,bool newton) {
    Inversion out;
    double lo=r.x0,hi=r.x1,x=lo+u*(hi-lo);
    const double target=u*om;
    for (int i=0;i<64;++i) {
        if (!newton) x=(lo+hi)/2;
        const double f=omega({r.x0,x,r.y0,r.y1})-target;
        ++out.cdf;
        if (newton && std::fabs(f)<=2e-14*om) { out.x=x; return out; }
        if (f<0.0) lo=x; else hi=x;
        if (!newton && i==43) break;
        if (newton && hi-lo<=4e-16*std::max({1.0,std::fabs(lo),std::fabs(hi)})) break;
        if (newton) {
            const double slope=marginal(x,r);
            ++out.derivative;
            const double next=x-f/slope;
            if (!(slope>0.0 && next>lo && next<hi)) { x=(lo+hi)/2; ++out.fallbacks; }
            else x=next;
        }
    }
    out.x=(lo+hi)/2;
    return out;
}
// Independent numerical integration of the positive marginal, used for auditing.
static double stableOmega(Rect r) {
    constexpr int n=1024;
    const double step=(r.x1-r.x0)/n;
    double sum=marginal(r.x0,r)+marginal(r.x1,r);
    for (int i=1;i<n;++i) sum+=(i%2?4.0:2.0)*marginal(r.x0+i*step,r);
    return sum*step/3;
}
struct Point {
    double x,y;
    Inversion inv;
};
static Point sample(Rect r,double om,double u,double v,bool newton) {
    const Inversion inv=invert(r,om,u,newton);
    const double x=inv.x,a=h*h+x*x;
    const double v0=r.y0/std::sqrt(a+r.y0*r.y0),v1=r.y1/std::sqrt(a+r.y1*r.y1);
    const double t=v0+v*(v1-v0);
    return {x,std::sqrt(a)*t/std::sqrt(1-t*t),inv};
}
static double score(Disk d,double om,Point p) {
    if ((p.x-d.x)*(p.x-d.x)+(p.y-d.y)*(p.y-d.y)<d.r*d.r) return 0.0;
    const double a=h*h+p.x*p.x+p.y*p.y;
    const double f=h*h/(pi*a*a),q=h/(om*a*std::sqrt(a));
    return f/q;
}
static double ks(std::vector<double> v) {
    std::sort(v.begin(),v.end());
    double d=0.0;
    for (size_t i=0;i<v.size();++i) {
        const double n=static_cast<double>(v.size());
        d=std::max({d,(i+1)/n-v[i],v[i]-i/n});
    }
    return d;
}
int main() {
    constexpr std::array<Rect,6> rects={{{-2,2,-2,2},{-3,3,-0.05,0.05},
        {-0.05,0.05,-3,3},{1,3,-1,1},{4,8,2,3},{8,8.01,-1,1}}};
    constexpr int trials=100,roots=512,auditN=20000;
    std::ofstream raw("experiments/125-safeguarded-solid-angle-inversion/results/exp125-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"scene,shadow,method,trial,estimate,reference,cdf_calls,derivative_calls,fallbacks,elapsed_us\n";
    std::cout<<std::setprecision(11)<<"Exp125 solid angle inversion, trials="<<trials<<" roots="<<roots<<"\n";
    for (size_t sc=0;sc<rects.size();++sc) {
        const Rect r=rects[sc];
        const double om=omega(r), stable=stableOmega(r);
        if (!(om>0.0 && stable>0.0)) return 1;
        std::cout<<"scene="<<sc<<" omega="<<om<<" stable_relative_difference="<<std::fabs(om-stable)/stable<<"\n";
        for (int method=0;method<2;++method) {
            double maxResidual=0.0,maxStableResidual=0.0;
            int cdf=0,deriv=0,fall=0;
            for (int i=0;i<1000;++i) {
                const double u=(i+0.5)/1000;
                const auto inv=invert(r,om,u,method==1);
                maxResidual=std::max(maxResidual,std::fabs(omega({r.x0,inv.x,r.y0,r.y1})/om-u));
                maxStableResidual=std::max(maxStableResidual,std::fabs(stableOmega({r.x0,inv.x,r.y0,r.y1})/stable-u));
                cdf+=inv.cdf; deriv+=inv.derivative; fall+=inv.fallbacks;
            }
            std::mt19937_64 rng(1250000ULL+sc);
            std::vector<double> xs,ys;
            xs.reserve(auditN); ys.reserve(auditN);
            double cross=0.0;
            for (int i=0;i<auditN;++i) {
                const Point p=sample(r,om,uniform(rng),uniform(rng),method==1);
                const double x=stableOmega({r.x0,p.x,r.y0,r.y1})/stable;
                const double a=h*h+p.x*p.x;
                const double y0=r.y0/std::sqrt(a+r.y0*r.y0),y1=r.y1/std::sqrt(a+r.y1*r.y1);
                const double y=(p.y/std::sqrt(a+p.y*p.y)-y0)/(y1-y0);
                xs.push_back(x); ys.push_back(y); cross+=(x-0.5)*(y-0.5);
            }
            std::cout<<"audit method="<<(method?"newton":"bisection")<<" max_cdf_residual="<<maxResidual
                     <<" independent_cdf_residual="<<maxStableResidual<<" mean_cdf_calls="<<cdf/1000.0
                     <<" mean_derivative_calls="<<deriv/1000.0<<" mean_fallbacks="<<fall/1000.0
                     <<" x_ks="<<ks(xs)<<" conditional_y_ks="<<ks(ys)<<" xy_corr_proxy="<<12*cross/auditN<<"\n";
        }
        for (int sh:{0,1}) {
            const double cx=(r.x0+r.x1)/2,cy=(r.y0+r.y1)/2;
            const Disk d{cx,cy,sh ? 0.35*std::min(r.x1-r.x0,r.y1-r.y0) : 0.0};
            const double truth=reference(r,d,1e-12);
            std::array<Stats,2> errors,squares,times,cdfCalls,derivCalls,falls;
            for (int t=0;t<trials;++t) for (int order=0;order<2;++order) {
                const int method=(order+t)%2;
                const std::uint64_t seed=12500000000ULL+sc*100000ULL+sh*10000ULL+t;
                std::mt19937_64 rng(seed);
                const auto start=std::chrono::steady_clock::now();
                double sum=0.0;
                int cdf=0,deriv=0,fall=0;
                for (int i=0;i<roots;++i) {
                    const Point p=sample(r,om,uniform(rng),uniform(rng),method==1);
                    sum+=score(d,om,p); cdf+=p.inv.cdf; deriv+=p.inv.derivative; fall+=p.inv.fallbacks;
                }
                const double us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
                const double estimate=sum/roots,e=estimate-truth;
                errors[method].add(e); squares[method].add(e*e); times[method].add(us);
                cdfCalls[method].add(cdf); derivCalls[method].add(deriv); falls[method].add(fall);
                raw<<sc<<','<<sh<<','<<(method?"newton":"bisection")<<','<<t<<','<<estimate<<','<<truth
                   <<','<<cdf<<','<<deriv<<','<<fall<<','<<us<<'\n';
            }
            for (int m=0;m<2;++m) std::cout<<"scene="<<sc<<" shadow="<<sh
                <<" method="<<(m?"newton":"bisection")<<" truth="<<truth<<" bias="<<errors[m].mean
                <<" bias_se="<<std::sqrt(errors[m].variance()/trials)<<" rmse="<<std::sqrt(squares[m].mean)
                <<" mean_us="<<times[m].mean<<" time_se="<<std::sqrt(times[m].variance()/trials)
                <<" cdf_calls_per_root="<<cdfCalls[m].mean/roots
                <<" derivative_calls_per_root="<<derivCalls[m].mean/roots
                <<" fallbacks_per_root="<<falls[m].mean/roots<<"\n";
        }
    }
    // Stress cancellation in the corner formula outside the benchmark range.
    const Rect stress{100,100.01,40,40.01};
    const double om=omega(stress),stable=stableOmega(stress);
    std::cout<<"stress omega="<<om<<" stable_omega="<<stable
             <<" relative_difference="<<std::fabs(om-stable)/stable<<"\n";
}
