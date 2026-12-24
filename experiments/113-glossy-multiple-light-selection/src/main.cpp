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

static double uniform(std::mt19937_64& rng) { return std::generate_canonical<double, 53>(rng); }
static Vec around(Vec axis, double cosine, double phi) {
    const Vec tangent = unit(cross(std::fabs(axis.z) < 0.9 ? Vec{0,0,1} : Vec{0,1,0}, axis));
    const Vec bitangent = cross(axis, tangent);
    const double sine = std::sqrt(std::max(0.0, 1.0 - cosine*cosine));
    return tangent * (sine*std::cos(phi)) + bitangent * (sine*std::sin(phi)) + axis * cosine;
}
struct Light { double x0, x1, y0, y1, radiance; };
constexpr double height = 2.0;
constexpr std::array<Light, 3> lights = {{{-3.1,-1.7,-0.7,0.7,0.5},
    {-0.65,0.65,-0.7,0.7,4.0}, {1.4,3.4,-0.7,0.7,1.2}}};
struct Disk { double x, y, radius; };
constexpr std::array<Disk, 3> disks = {{{0,0,0},{0.3,0.1,0.7},{0,0,1.7}}};
struct Scene { Vec reflection; int exponent; Disk disk; };
static double area(const Light& l) { return (l.x1-l.x0)*(l.y1-l.y0); }
static double lobe(const Scene& s, Vec wi) {
    return std::pow(std::max(0.0, dot(s.reflection,wi)), s.exponent);
}
static double brdf(const Scene& s, Vec wi) {
    return (s.exponent+2.0)/(2.0*PI)*lobe(s,wi);
}
static bool visible(Disk d, double x, double y) {
    return (x-d.x)*(x-d.x)+(y-d.y)*(y-d.y) >= d.radius*d.radius;
}
static int hit(Vec wi, double& r2, double& x, double& y) {
    if (wi.z <= 0.0) return -1;
    const double t = height/wi.z;
    x = t*wi.x; y = t*wi.y; r2 = t*t;
    for (int i = 0; i < 3; ++i) {
        const Light& l = lights[i];
        if (x >= l.x0 && x <= l.x1 && y >= l.y0 && y <= l.y1) return i;
    }
    return -1;
}
static std::array<double,3> powerProb() {
    std::array<double,3> p{};
    double sum = 0.0;
    for (int i=0; i<3; ++i) { p[i]=area(lights[i])*lights[i].radiance; sum+=p[i]; }
    for (double& v:p) v/=sum;
    return p;
}
// A 4x4 midpoint rule per light estimates its glossy contribution.
static std::array<double,3> glossyProb(const Scene& s) {
    std::array<double,3> p{};
    double sum=0.0;
    for (int i=0; i<3; ++i) {
        const Light& l=lights[i];
        for (int a=0; a<4; ++a) for (int b=0; b<4; ++b) {
            const double x=l.x0+(a+0.5)*(l.x1-l.x0)/4;
            const double y=l.y0+(b+0.5)*(l.y1-l.y0)/4;
            if (!visible(s.disk,x,y)) continue;
            const Vec v{x,y,height};
            const double r2=dot(v,v);
            const Vec wi=v*(1.0/std::sqrt(r2));
            p[i]+=l.radiance*brdf(s,wi)*wi.z*wi.z/r2;
        }
        p[i]*=area(l)/16.0;
        sum+=p[i];
    }
    const auto safe=powerProb();
    if (!(sum>0.0)) return safe;
    for (int i=0; i<3; ++i) p[i]=0.95*p[i]/sum+0.05*safe[i];
    return p;
}
static Vec sampleArea(const std::array<double,3>& p, std::mt19937_64& rng) {
    const double u=uniform(rng);
    const int i=u<p[0]?0:u<p[0]+p[1]?1:2;
    const Light& l=lights[i];
    return unit({l.x0+uniform(rng)*(l.x1-l.x0),l.y0+uniform(rng)*(l.y1-l.y0),height});
}
static Vec sampleGlossy(const Scene& s, std::mt19937_64& rng) {
    return around(s.reflection,std::pow(uniform(rng),1.0/(s.exponent+1.0)),2*PI*uniform(rng));
}
struct Sample { double value; bool hit; bool check; };
static Sample sample(const Scene& s, const std::array<double,3>& power,
                     const std::array<double,3>& aware, int method, std::mt19937_64& rng) {
    // 0 power area, 1 aware area, 2 glossy, 3 power+glossy, 4 aware+glossy.
    const bool glossy=method==2 || ((method==3 || method==4) && uniform(rng)<0.5);
    const Vec wi=glossy ? sampleGlossy(s,rng) : sampleArea(method==0 || method==3 ? power : aware,rng);
    double r2=0.0,x=0.0,y=0.0;
    const int i=hit(wi,r2,x,y);
    if (i<0) return {0.0,false,false};
    if (!visible(s.disk,x,y)) return {0.0,true,true};
    const double pg=(s.exponent+1.0)/(2*PI)*lobe(s,wi);
    const double paPower=power[i]*r2/(area(lights[i])*wi.z);
    const double paAware=aware[i]*r2/(area(lights[i])*wi.z);
    const double q=method==0 ? paPower : method==1 ? paAware : method==2 ? pg
                   : method==3 ? (paPower+pg)/2 : (paAware+pg)/2;
    return {q>0.0 ? lights[i].radiance*brdf(s,wi)*wi.z/q : 0.0,true,true};
}

// Integrate visible portions of each rectangle using Gauss nodes in y.
static double sliceGlossy(const Scene& s, const Light& l, double x, const std::vector<Node>& nodes) {
    std::array<double,4> ends{l.y0,l.y1,l.y1,l.y1};
    int spans=1;
    const double dx=x-s.disk.x;
    if (s.disk.radius>0 && std::fabs(dx)<s.disk.radius) {
        const double dy=std::sqrt(std::max(0.0,s.disk.radius*s.disk.radius-dx*dx));
        const double lo=std::max(l.y0,s.disk.y-dy), hi=std::min(l.y1,s.disk.y+dy);
        if (hi>lo) { ends={l.y0,lo,hi,l.y1}; spans=2; }
    }
    double sum=0.0;
    for (int k=0; k<spans; ++k) {
        const double a=spans==1 ? l.y0 : ends[k*2];
        const double b=spans==1 ? l.y1 : ends[k*2+1];
        for (const auto& node:nodes) {
            const double y=(a+b)/2+node.x*(b-a)/2;
            const Vec v{x,y,height};
            const double r2=dot(v,v);
            const Vec wi=v*(1.0/std::sqrt(r2));
            sum+=node.w*(b-a)/2*brdf(s,wi)*wi.z*wi.z/r2* l.radiance;
        }
    }
    return sum;
}
static double adaptive(const Scene& s,const Light& l,const std::vector<Node>& nodes,
                       double a,double b,double fa,double fm,double fb,double whole,double tol,int depth) {
    const double m=(a+b)/2, fl=sliceGlossy(s,l,(a+m)/2,nodes), fr=sliceGlossy(s,l,(m+b)/2,nodes);
    const double left=(m-a)*(fa+4*fl+fm)/6, right=(b-m)*(fm+4*fr+fb)/6;
    const double delta=left+right-whole;
    if (depth==0 || std::fabs(delta)<=15*tol) return left+right+delta/15;
    return adaptive(s,l,nodes,a,m,fa,fl,fm,left,tol/2,depth-1)
         + adaptive(s,l,nodes,m,b,fm,fr,fb,right,tol/2,depth-1);
}
static double reference(const Scene& s,const std::vector<Node>& nodes,double tol) {
    double result=0.0;
    for (const Light& l:lights) {
        std::vector<double> cuts{l.x0,l.x1};
        auto cut=[&](double x){ if (x>l.x0 && x<l.x1) cuts.push_back(x); };
        if (s.disk.radius>0) {
            cut(s.disk.x-s.disk.radius); cut(s.disk.x+s.disk.radius);
            for (double y:{l.y0,l.y1}) {
                const double dy=y-s.disk.y;
                if (std::fabs(dy)<s.disk.radius) {
                    const double dx=std::sqrt(s.disk.radius*s.disk.radius-dy*dy);
                    cut(s.disk.x-dx); cut(s.disk.x+dx);
                }
            }
        }
        std::sort(cuts.begin(),cuts.end());
        for (size_t i=1;i<cuts.size();++i) {
            const double a=cuts[i-1],b=cuts[i],m=(a+b)/2;
            const double fa=sliceGlossy(s,l,a,nodes), fm=sliceGlossy(s,l,m,nodes), fb=sliceGlossy(s,l,b,nodes);
            result+=adaptive(s,l,nodes,a,b,fa,fm,fb,(b-a)*(fa+4*fm+fb)/6,tol/20,20);
        }
    }
    return result;
}
struct Stats {
    int n=0, hits=0, checks=0;
    double mean=0.0,m2=0.0;
    void add(Sample s) {
        ++n; hits+=s.hit; checks+=s.check;
        const double d=s.value-mean;
        mean+=d/n; m2+=d*(s.value-mean);
    }
    double variance() const { return n>1 ? m2/(n-1) : 0.0; }
};
struct Moments {
    int n=0;
    double mean=0.0,m2=0.0;
    void add(double x) {
        ++n; const double d=x-mean; mean+=d/n; m2+=d*(x-mean);
    }
    double se() const { return std::sqrt(std::max(0.0,m2/(n-1)/n)); }
};
int main() {
    constexpr int trials=100, roots=1024;
    constexpr const char* names[]={"power_area","aware_area","glossy","power_mis","aware_mis"};
    const auto q16=gaussLegendre(64),q32=gaussLegendre(128);
    const auto power=powerProb();
    std::ofstream raw("experiments/113-glossy-multiple-light-selection/results/exp113-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"angle,exponent,shadow,method,trial,truth,estimate,sample_variance,hits,visibility_checks\n";
    std::cout<<std::setprecision(10)<<"Exp113 glossy multiple lights, trials="<<trials<<" roots="<<roots<<"\n";
    for (int angle:{15,35,55}) for (int exponent:{8,64,256}) for (int sh=0;sh<3;++sh) {
        const double theta=angle*PI/180;
        const Scene s{{-std::sin(theta),0,std::cos(theta)},exponent,disks[sh]};
        const auto aware=glossyProb(s);
        const double truth=reference(s,q32,1e-12), coarse=reference(s,q16,1e-10);
        if (!(truth>0.0) || std::fabs(truth-coarse)>1e-7) return 1;
        std::cout<<"angle="<<angle<<" exponent="<<exponent<<" shadow="<<sh<<" truth="<<truth
                 <<" ref_difference="<<std::fabs(truth-coarse)<<" aware_p="
                 <<aware[0]<<"/"<<aware[1]<<"/"<<aware[2]<<"\n";
        for (int method=0;method<5;++method) {
            Moments errors,squares;
            double hits=0.0,checks=0.0,vars=0.0;
            int covered=0;
            for (int t=0;t<trials;++t) {
                const std::uint64_t seed=11300000000ULL+angle*10000000ULL+exponent*10000ULL+sh*1000ULL+method*100ULL+t;
                std::mt19937_64 rng(seed);
                Stats st;
                for (int k=0;k<roots;++k) st.add(sample(s,power,aware,method,rng));
                const double error=st.mean-truth, var=st.variance()/roots;
                errors.add(error); squares.add(error*error);
                hits+=st.hits; checks+=st.checks; vars+=var;
                covered+=std::fabs(error)<=1.96*std::sqrt(var);
                raw<<angle<<','<<exponent<<','<<sh<<','<<names[method]<<','<<t<<','<<truth<<','
                   <<st.mean<<','<<var<<','<<st.hits<<','<<st.checks<<'\n';
            }
            std::cout<<"method="<<names[method]<<" relative_bias="<<errors.mean/truth
                     <<" relative_bias_se="<<errors.se()/truth<<" relative_rmse="<<std::sqrt(squares.mean)/truth
                     <<" mean_relative_var="<<vars/trials/truth/truth<<" mean_hits="<<hits/trials
                     <<" mean_checks="<<checks/trials<<" coverage="<<covered<<"/"<<trials<<"\n";
        }
    }
}
