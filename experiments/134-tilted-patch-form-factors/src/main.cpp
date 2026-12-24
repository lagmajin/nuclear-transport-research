#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

constexpr double PI = 3.14159265358979323846;
struct Vec {
    double x, y, z;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec operator*(double s) const { return {x*s, y*s, z*s}; }
};
static double dot(Vec a, Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static Vec cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
static Vec unit(Vec a) { return a * (1.0 / std::sqrt(dot(a,a))); }
static double uniform(std::mt19937_64& rng) { return std::generate_canonical<double, 53>(rng); }
static Vec around(Vec axis, double cosine, double phi) {
    const Vec tangent = unit(cross(std::fabs(axis.z) < 0.9 ? Vec{0,0,1} : Vec{0,1,0}, axis));
    const Vec bitangent = cross(axis, tangent);
    const double sine = std::sqrt(std::max(0.0, 1.0 - cosine*cosine));
    return tangent * (sine*std::cos(phi)) + bitangent * (sine*std::sin(phi)) + axis * cosine;
}
struct Node { double x, w; };
static std::vector<Node> gaussLegendre(int n) {
    std::vector<Node> nodes(n);
    for (int i = 0; i < (n+1)/2; ++i) {
        double x = std::cos(PI*(i+0.75)/(n+0.5)), derivative = 0.0;
        for (int it = 0; it < 50; ++it) {
            double p0 = 1.0, p1 = x;
            for (int k = 2; k <= n; ++k) {
                const double p = ((2.0*k-1.0)*x*p1-(k-1.0)*p0)/k;
                p0 = p1; p1 = p;
            }
            derivative = n*(x*p1-p0)/(x*x-1.0);
            const double dx = p1/derivative;
            x -= dx;
            if (std::fabs(dx) < 2e-15) break;
        }
        const double w = 2.0/((1.0-x*x)*derivative*derivative);
        nodes[i] = {-x,w}; nodes[n-1-i] = {x,w};
    }
    return nodes;
}

struct Patch {
    Vec center, u, v, normal;
    double hu, hv;
    double area() const { return 4.0*hu*hv; }
    Vec point(double a,double b) const { return center+u*(hu*a)+v*(hv*b); }
};
struct Stats {
    int n=0;
    double mean=0.0,m2=0.0;
    void add(double x) {
        ++n; const double d=x-mean; mean+=d/n; m2+=d*(x-mean);
    }
    double variance() const { return n>1?m2/(n-1):0.0; }
    double se() const { return std::sqrt(variance()/n); }
};
static double kernel(Vec a,Vec na,Vec b,Vec nb) {
    const Vec d=b+a*(-1.0);
    const double r2=dot(d,d);
    if (!(r2>0.0)) return 0.0;
    const Vec w=d*(1.0/std::sqrt(r2));
    return std::max(0.0,dot(na,w))*std::max(0.0,-dot(nb,w))/(PI*r2);
}
static double quadrature(const Patch& a,const Patch& b,const std::vector<Node>& nodes) {
    long double sum=0.0L;
    for (const auto& au:nodes) for (const auto& av:nodes)
        for (const auto& bu:nodes) for (const auto& bv:nodes) {
            const double k=kernel(a.point(au.x,av.x),a.normal,b.point(bu.x,bv.x),b.normal);
            sum+=static_cast<long double>(au.w*av.w*bu.w*bv.w*k);
        }
    // Each of the four uniform coordinates contributes a factor of 1/2.
    return b.area()*static_cast<double>(sum)/16.0;
}
static Vec randomPoint(const Patch& p,std::mt19937_64& rng) {
    const double a=2.0*uniform(rng)-1.0,b=2.0*uniform(rng)-1.0;
    return p.point(a,b);
}
static bool cosineHit(const Patch& from,const Patch& to,std::mt19937_64& rng) {
    const Vec origin=randomPoint(from,rng);
    const Vec wi=around(from.normal,std::sqrt(uniform(rng)),2.0*PI*uniform(rng));
    const double denom=dot(to.normal,wi);
    // A hit must arrive on the front side of the destination.
    if (!(denom<0.0)) return false;
    const double t=dot(to.center+origin*(-1.0),to.normal)/denom;
    if (!(t>0.0)) return false;
    const Vec q=origin+wi*t+to.center*(-1.0);
    return std::fabs(dot(q,to.u))<=to.hu && std::fabs(dot(q,to.v))<=to.hv;
}
int main() {
    constexpr int trials=200, roots=10000;
    const Patch a{{0,0,0},{1,0,0},{0,1,0},{0,0,1},0.8,0.6};
    const auto q8=gaussLegendre(8),q16=gaussLegendre(16),q24=gaussLegendre(24);
    std::ofstream raw("experiments/134-tilted-patch-form-factors/results/exp134-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"angle,trial,area_ab,area_ba,ray_ab,ray_ba,area_var_ab,ray_var_ab,reference_ab,reference_ba\n";
    std::cout<<std::setprecision(11)<<"Exp134 diffuse patch form factors, roots="<<roots<<" trials="<<trials<<"\n";
    struct Case { int angle; Vec center; };
    const std::array<Case,4> cases={{{0,{0,0,4}},{30,{1,0.3,4}},
                                     {55,{0.5,0,3.5}},{120,{0,0,4}}}};
    for (const auto& c:cases) {
        const double theta=c.angle*PI/180.0,s=std::sin(theta),co=std::cos(theta);
        const Patch b{c.center,{co,0,s},{0,1,0},{s,0,-co},0.9,0.5};
        const double ref8=quadrature(a,b,q8),ref16=quadrature(a,b,q16),ref=quadrature(a,b,q24);
        const double reverse=quadrature(b,a,q24);
        std::cout<<"angle="<<c.angle<<" area_a="<<a.area()<<" area_b="<<b.area()
                 <<" reference_ab="<<ref<<" reference_ba="<<reverse
                 <<" quadrature_diff_8_16="<<std::fabs(ref8-ref16)
                 <<" quadrature_diff_16_24="<<std::fabs(ref16-ref)
                 <<" reciprocity_residual="<<std::fabs(a.area()*ref-b.area()*reverse)<<"\n";
        Stats eArea,eRay,eRayBack,recipArea,recipRay,areaSq,raySq,va,vr;
        int coverArea=0,coverRay=0;
        for (int t=0;t<trials;++t) {
            std::mt19937_64 pairRng(13400000000ULL+c.angle*100000ULL+t*3ULL);
            std::mt19937_64 forwardRng(13400000001ULL+c.angle*100000ULL+t*3ULL);
            std::mt19937_64 reverseRng(13400000002ULL+c.angle*100000ULL+t*3ULL);
            Stats pair,ray,back;
            for (int i=0;i<roots;++i) {
                const Vec pa=randomPoint(a,pairRng),pb=randomPoint(b,pairRng);
                pair.add(kernel(pa,a.normal,pb,b.normal));
                ray.add(cosineHit(a,b,forwardRng)?1.0:0.0);
                back.add(cosineHit(b,a,reverseRng)?1.0:0.0);
            }
            const double ab=b.area()*pair.mean,ba=a.area()*pair.mean;
            const double varArea=b.area()*b.area()*pair.variance()/roots;
            const double varRay=ray.variance()/roots;
            const double ea=ab-ref,er=ray.mean-ref;
            eArea.add(ea);eRay.add(er);eRayBack.add(back.mean-reverse);
            recipArea.add(a.area()*ab-b.area()*ba);
            recipRay.add(a.area()*ray.mean-b.area()*back.mean);
            areaSq.add(ea*ea);raySq.add(er*er);va.add(varArea);vr.add(varRay);
            coverArea+=std::fabs(ea)<=1.96*std::sqrt(varArea);
            coverRay+=std::fabs(er)<=1.96*std::sqrt(varRay);
            raw<<c.angle<<','<<t<<','<<ab<<','<<ba<<','<<ray.mean<<','<<back.mean
               <<','<<varArea<<','<<varRay<<','<<ref<<','<<reverse<<'\n';
        }
        std::cout<<"  area_rmse="<<std::sqrt(areaSq.mean)<<" ray_rmse="<<std::sqrt(raySq.mean)
                 <<" area_bias="<<eArea.mean<<" area_bias_se="<<eArea.se()
                 <<" ray_bias="<<eRay.mean<<" ray_bias_se="<<eRay.se()
                 <<" reverse_ray_bias="<<eRayBack.mean<<" reverse_bias_se="<<eRayBack.se()<<"\n"
                 <<"  area_reciprocity_mean="<<recipArea.mean<<" ray_reciprocity_mean="<<recipRay.mean
                 <<" ray_reciprocity_se="<<recipRay.se()
                 <<" area_coverage="<<coverArea<<"/"<<trials<<" ray_coverage="<<coverRay<<"/"<<trials
                 <<" area_mean_var="<<va.mean<<" ray_mean_var="<<vr.mean<<"\n";
    }
}
