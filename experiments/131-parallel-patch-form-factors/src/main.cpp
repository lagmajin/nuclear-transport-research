#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

constexpr double pi=3.14159265358979323846;
struct Rect { double x0,x1,y0,y1; };
struct Scene { Rect a,b; double h; };
static double area(Rect r) { return (r.x1-r.x0)*(r.y1-r.y0); }
static double u(std::mt19937_64& rng) {
    return (static_cast<double>(rng()>>12)+0.5)/4503599627370496.0;
}
struct Stats {
    int n=0; double mean=0,m2=0;
    void add(double x) { ++n; const double d=x-mean; mean+=d/n; m2+=d*(x-mean); }
    double var() const { return n>1 ? m2/(n-1) : 0; }
};
struct Node { double x,w; };
static std::vector<Node> gauss(int n) {
    std::vector<Node> v(n);
    for (int i=0;i<(n+1)/2;++i) {
        double z=std::cos(pi*(i+0.75)/(n+0.5)), derivative=0;
        for (int it=0;it<20;++it) {
            double p=1,q=0;
            for (int j=1;j<=n;++j) { const double old=q; q=p; p=((2*j-1)*z*q-(j-1)*old)/j; }
            derivative=n*(z*p-q)/(z*z-1);
            const double next=z-p/derivative;
            if (std::fabs(next-z)<2e-16) { z=next; break; }
            z=next;
        }
        const double w=2/((1-z*z)*derivative*derivative);
        v[i]={-z,w}; v[n-1-i]={z,w};
    }
    return v;
}
static double overlap(double a0,double a1,double b0,double b1,double d) {
    return std::max(0.0,std::min(a1,b1-d)-std::max(a0,b0-d));
}
static std::vector<double> cuts(double a0,double a1,double b0,double b1) {
    std::vector<double> c={b0-a1,b0-a0,b1-a1,b1-a0};
    std::sort(c.begin(),c.end());
    return c;
}
static double kernel(double x,double y,double h) {
    const double r2=h*h+x*x+y*y;
    return h*h/(pi*r2*r2);
}
// Convolve the two rectangular areas into displacement coordinates.
static double reference(Scene s,const std::vector<Node>& nodes) {
    const auto xs=cuts(s.a.x0,s.a.x1,s.b.x0,s.b.x1);
    const auto ys=cuts(s.a.y0,s.a.y1,s.b.y0,s.b.y1);
    double sum=0;
    for (int i=1;i<4;++i) for (int j=1;j<4;++j) {
        const double dx=(xs[i]-xs[i-1])/2, dy=(ys[j]-ys[j-1])/2;
        if (dx==0 || dy==0) continue;
        for (const auto& a:nodes) for (const auto& b:nodes) {
            const double x=(xs[i]+xs[i-1])/2+dx*a.x;
            const double y=(ys[j]+ys[j-1])/2+dy*b.x;
            sum+=dx*dy*a.w*b.w*overlap(s.a.x0,s.a.x1,s.b.x0,s.b.x1,x)*
                 overlap(s.a.y0,s.a.y1,s.b.y0,s.b.y1,y)*kernel(x,y,s.h);
        }
    }
    return sum/area(s.a);
}
static std::array<double,2> point(Rect r,std::mt19937_64& rng) {
    return {r.x0+(r.x1-r.x0)*u(rng),r.y0+(r.y1-r.y0)*u(rng)};
}
static double sample(Scene s,int method,std::mt19937_64& rng) {
    if (method==2) {
        const auto a=point(s.a,rng), b=point(s.b,rng);
        return area(s.b)*kernel(b[0]-a[0],b[1]-a[1],s.h);
    }
    const Rect src=method==0 ? s.a : s.b, dst=method==0 ? s.b : s.a;
    const auto p=point(src,rng);
    const double v=u(rng), phi=2*pi*u(rng), d=s.h*std::sqrt(v/(1-v));
    const double x=p[0]+d*std::cos(phi), y=p[1]+d*std::sin(phi);
    const bool hit=x>=dst.x0 && x<=dst.x1 && y>=dst.y0 && y<=dst.y1;
    return hit ? (method==0 ? 1.0 : area(s.b)/area(s.a)) : 0.0;
}
int main() {
    constexpr std::array<Scene,4> scenes={{{{-1,1,-1,1},{-1,1,-1,1},0.2},
        {{-1,1,-1,1},{-0.5,0.5,-0.5,0.5},1},
        {{-1,1,-1,1},{2,3,-0.5,0.5},1},
        {{-1,1,-1,1},{-0.5,0.5,-0.5,0.5},4}}};
    constexpr int trials=400;
    const char* names[]={"cosine_ab","cosine_ba_scaled","area_pair"};
    const auto q64=gauss(64), q128=gauss(128);
    std::ofstream raw("experiments/131-parallel-patch-form-factors/results/exp131-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "scene,n,method,trial,estimate,variance,reference\n";
    std::cout << std::setprecision(10) << "Exp131 parallel patch form factors\n";
    for (size_t j=0;j<scenes.size();++j) {
        const Scene s=scenes[j], reverse{s.b,s.a,s.h};
        const double truth=reference(s,q128);
        std::cout << "scene=" << j << " reference=" << truth
                  << " quadrature_diff=" << std::fabs(truth-reference(s,q64))
                  << " reciprocity_error=" << std::fabs(area(s.a)*truth-area(s.b)*reference(reverse,q128)) << "\n";
        for (int n:{256,4096}) for (int method=0;method<3;++method) {
            Stats errors; double predicted=0;
            for (int t=0;t<trials;++t) {
                std::mt19937_64 rng(131000000ULL+j*10000000ULL+n*1000ULL+method*400ULL+t);
                Stats samples;
                for (int i=0;i<n;++i) samples.add(sample(s,method,rng));
                const double v=samples.var()/n;
                errors.add(samples.mean-truth); predicted+=v;
                raw << j << ',' << n << ',' << names[method] << ',' << t << ',' << samples.mean
                    << ',' << v << ',' << truth << '\n';
            }
            std::cout << "n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " rmse=" << std::sqrt(errors.var()*(trials-1)/trials+errors.mean*errors.mean)
                      << " rms_se=" << std::sqrt(predicted/trials) << "\n";
        }
    }
}
