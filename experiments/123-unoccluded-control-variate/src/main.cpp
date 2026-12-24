#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

constexpr double pi=3.14159265358979323846, h=2.0;
struct Rect { double x0,x1,y0,y1; };
struct Disk { double x,y,r; };
constexpr Rect rect{-2,2,-2,2};
static double kernel(double x,double y) {
    const double a=h*h+x*x+y*y;
    return h*h/(pi*a*a);
}
static double uniform(std::mt19937_64& rng) {
    return std::generate_canonical<double,53>(rng);
}
// Boundary flux of (x,y)/(2 pi (h^2+x^2+y^2)).
static double edge(double fixed,double a,double b) {
    const double s=std::sqrt(h*h+fixed*fixed);
    return fixed*(std::atan(b/s)-std::atan(a/s))/s;
}
static double exactRectangle(Rect r) {
    return (edge(r.x1,r.y0,r.y1)-edge(r.x0,r.y0,r.y1)
           +edge(r.y1,r.x0,r.x1)-edge(r.y0,r.x0,r.x1))/(2*pi);
}
static double primitive(double x,double y) {
    const double a=h*h+x*x, s=std::sqrt(a);
    return h*h/pi*(y/(2*a*(a+y*y))+std::atan(y/s)/(2*a*s));
}
template<class F> static double simpson(const F& f,double a,double b,double fa,double fm,
                                        double fb,double whole,double tol,int depth) {
    const double m=0.5*(a+b), l=0.5*(a+m), r=0.5*(m+b);
    const double fl=f(l), fr=f(r);
    const double left=(m-a)*(fa+4*fl+fm)/6, right=(b-m)*(fm+4*fr+fb)/6;
    const double delta=left+right-whole;
    if (depth==0 || std::fabs(delta)<=15*tol) return left+right+delta/15;
    return simpson(f,a,m,fa,fl,fm,left,tol/2,depth-1)
          +simpson(f,m,b,fm,fr,fb,right,tol/2,depth-1);
}
template<class F> static double integrate(const F& f,double a,double b,double tol) {
    const double m=0.5*(a+b), fa=f(a), fm=f(m), fb=f(b);
    return simpson(f,a,b,fa,fm,fb,(b-a)*(fa+4*fm+fb)/6,tol,24);
}
static double rectangleQuadrature(Rect r,double tol) {
    const auto f=[&](double x) { return primitive(x,r.y1)-primitive(x,r.y0); };
    return integrate(f,r.x0,r.x1,tol);
}
// x=c+r sin(theta) removes the circular endpoint square root.
static double blockedQuadrature(Disk d,double tol) {
    const auto f=[&](double theta) {
        const double x=d.x+d.r*std::sin(theta), dy=d.r*std::cos(theta);
        return (primitive(x,d.y+dy)-primitive(x,d.y-dy))*dy;
    };
    return integrate(f,-pi/2,pi/2,tol);
}
struct Stats {
    int n=0, hits=0;
    double mean=0,m2=0;
    void add(double x,bool hit) {
        ++n; hits+=hit;
        const double d=x-mean;
        mean+=d/n; m2+=d*(x-mean);
    }
    double se() const { return std::sqrt(std::max(0.0,m2/(n-1)/n)); }
};
static Stats sample(int method,int n,Disk d,double full,std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    const double area=(rect.x1-rect.x0)*(rect.y1-rect.y0), diskArea=pi*d.r*d.r;
    Stats st;
    for (int i=0; i<n; ++i) {
        if (method==2) {
            const double radius=d.r*std::sqrt(uniform(rng)), phi=2*pi*uniform(rng);
            const double x=d.x+radius*std::cos(phi), y=d.y+radius*std::sin(phi);
            st.add(full-diskArea*kernel(x,y),true);
        } else {
            const double x=rect.x0+(rect.x1-rect.x0)*uniform(rng);
            const double y=rect.y0+(rect.y1-rect.y0)*uniform(rng);
            const bool blocked=(x-d.x)*(x-d.x)+(y-d.y)*(y-d.y)<d.r*d.r;
            if (method==0) st.add(blocked ? 0.0 : area*kernel(x,y),blocked);
            else st.add(full-(blocked ? area*kernel(x,y) : 0.0),blocked);
        }
    }
    return st;
}
struct Summary {
    double error=0,error2=0,se=0,us=0,hits=0;
    int cover=0, zeroSE=0;
};
int main() {
    constexpr int trials=300;
    constexpr std::array<double,5> radii={0.03,0.10,0.35,0.8,1.1};
    constexpr std::array<std::array<double,2>,2> centers={{{0,0},{0.85,0.65}}};
    constexpr const char* names[]={"direct","control","blocked"};
    const auto setupStart=std::chrono::steady_clock::now();
    const double full=exactRectangle(rect);
    const double setupUs=std::chrono::duration<double,std::micro>(
        std::chrono::steady_clock::now()-setupStart).count();
    const double fullRef=rectangleQuadrature(rect,1e-14);
    std::ofstream raw("experiments/123-unoccluded-control-variate/results/exp123-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "center,radius,n,method,trial,reference,estimate,se,blocked_samples,elapsed_us\n";
    std::cout << std::setprecision(10) << "Exp123 unoccluded control variate\n"
              << "full_exact=" << full << " quadrature_error=" << full-fullRef
              << " setup_us=" << setupUs << " trials=" << trials << "\n";
    for (size_t c=0; c<centers.size(); ++c) for (double radius : radii) {
        const Disk d{centers[c][0],centers[c][1],radius};
        if (d.x-d.r<rect.x0 || d.x+d.r>rect.x1 || d.y-d.r<rect.y0 || d.y+d.r>rect.y1) return 1;
        const double blocked=blockedQuadrature(d,1e-14);
        const double truth=full-blocked;
        const double refDiff=std::fabs(blocked-blockedQuadrature(d,1e-11));
        std::cout << "\ncenter=" << c << " radius=" << radius << " truth=" << truth
                  << " blocked_integral=" << blocked << " ref_diff=" << refDiff << "\n";
        for (int n : {64,512,4096}) {
            std::array<Summary,3> summaries{};
            for (int trial=0; trial<trials; ++trial) for (int order=0; order<3; ++order) {
                const int method=(order+trial)%3;
                const std::uint64_t seed=123000000ULL+c*10000000ULL
                    +static_cast<std::uint64_t>(std::lround(radius*1000))*10000ULL
                    +n*10ULL+trial*3ULL+(method==2 ? 1ULL : 0ULL);
                const auto t=std::chrono::steady_clock::now();
                const Stats st=sample(method,n,d,full,seed);
                const double us=std::chrono::duration<double,std::micro>(
                    std::chrono::steady_clock::now()-t).count();
                const double error=st.mean-truth, se=st.se();
                auto& s=summaries[method];
                s.error+=error; s.error2+=error*error; s.se+=se; s.us+=us; s.hits+=st.hits;
                s.cover+=std::fabs(error)<=1.96*se;
                s.zeroSE+=se==0.0;
                raw << c << ',' << radius << ',' << n << ',' << names[method] << ',' << trial
                    << ',' << truth << ',' << st.mean << ',' << se << ',' << st.hits << ',' << us << '\n';
            }
            for (int method=0; method<3; ++method) {
                const auto& s=summaries[method];
                std::cout << "n=" << n << " method=" << names[method] << " bias=" << s.error/trials
                          << " rmse=" << std::sqrt(s.error2/trials) << " mean_se=" << s.se/trials
                          << " coverage=" << s.cover << "/" << trials << " zero_se=" << s.zeroSE
                          << " mean_hits=" << s.hits/trials << " mean_us=" << s.us/trials << "\n";
            }
        }
    }
}
