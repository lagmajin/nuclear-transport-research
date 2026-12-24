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
// Adjacent perpendicular rectangles share an edge of length W.
static double duffy(double L,double H,double W,const std::vector<Node>& q) {
    double sum=0;
    // Split the unit cube according to its largest coordinate. Integrate
    // the common radial coordinate analytically after cancellation of t^2.
    for (int m=0;m<3;++m) for (const auto& a:q) for (const auto& b:q) {
        std::array<double,3> v{};
        v[m]=1; v[(m+1)%3]=(1+a.x)/2; v[(m+2)%3]=(1+b.x)/2;
        const double r2=L*L*v[0]*v[0]+H*H*v[1]*v[1]+W*W*v[2]*v[2];
        sum+=a.w*b.w*v[0]*v[1]*(1-v[2]/2)/(r2*r2);
    }
    return sum*L*L*H*H*W*W/(2*pi*L*W);
}
static double sectorValue(double L,double H,double W,int m,double a,double b) {
    std::array<double,3> v{};v[m]=1;v[(m+1)%3]=a;v[(m+2)%3]=b;
    const double r2=L*L*v[0]*v[0]+H*H*v[1]*v[1]+W*W*v[2]*v[2];
    return v[0]*v[1]*(1-v[2]/2)/(r2*r2);
}
static double gaussRect(double L,double H,double W,int m,double a0,double a1,
                        double b0,double b1,const std::vector<Node>& q,double factor) {
    double s=0;const double ah=(a1-a0)/2,bh=(b1-b0)/2;
    for(const auto& x:q)for(const auto& y:q)
        s+=x.w*y.w*sectorValue(L,H,W,m,(a0+a1)/2+ah*x.x,(b0+b1)/2+bh*y.x);
    return factor*ah*bh*s;
}
struct Integral { double value; std::uint64_t evaluations; int leaves; int depthLimited; };
static Integral adaptive(double L,double H,double W,int m,double a0,double a1,double b0,double b1,
                         double tolerance,int depth,const std::vector<Node>& q8,const std::vector<Node>& q16,
                         double factor) {
    const double low=gaussRect(L,H,W,m,a0,a1,b0,b1,q8,factor);
    const double high=gaussRect(L,H,W,m,a0,a1,b0,b1,q16,factor);
    if(depth==0||std::fabs(high-low)<=tolerance)return {high,64+256,1,depth==0&&std::fabs(high-low)>tolerance?1:0};
    const double am=(a0+a1)/2,bm=(b0+b1)/2;
    const std::array<Integral,4> children={
        adaptive(L,H,W,m,a0,am,b0,bm,tolerance/4,depth-1,q8,q16,factor),
        adaptive(L,H,W,m,am,a1,b0,bm,tolerance/4,depth-1,q8,q16,factor),
        adaptive(L,H,W,m,a0,am,bm,b1,tolerance/4,depth-1,q8,q16,factor),
        adaptive(L,H,W,m,am,a1,bm,b1,tolerance/4,depth-1,q8,q16,factor)};
    Integral out{0,64+256,0,0};
    for(const auto& c:children){out.value+=c.value;out.evaluations+=c.evaluations;out.leaves+=c.leaves;out.depthLimited+=c.depthLimited;}
    return out;
}
static Integral adaptiveDuffy(double L,double H,double W,double relTol,const std::vector<Node>& q8,
                              const std::vector<Node>& q16) {
    const double factor=2*L*L*H*H*W*W/(pi*L*W);
    const double coarse=duffy(L,H,W,q8),tol=relTol*std::fabs(coarse)/3;
    Integral total{0,0,0,0};
    for(int m=0;m<3;++m){const auto s=adaptive(L,H,W,m,0,1,0,1,tol,12,q8,q16,factor);
        total.value+=s.value;total.evaluations+=s.evaluations;total.leaves+=s.leaves;total.depthLimited+=s.depthLimited;}
    return total;
}
int main() {
    constexpr std::array<std::array<double,3>,10> scenes={{{1,1,1},{10,.01,1},{.01,10,1},
        {.01,.01,10},{10,10,.01},{1,1,100},{100,1,1},{1,100,1},{10,.1,.1},{.1,10,.1}}};
    const auto q8=gauss(8),q16=gauss(16),q384=gauss(384),q512=gauss(512);
    std::ofstream csv("experiments/145-adaptive-duffy-quadrature/results/exp145.csv");
    if(!csv)return 1;
    csv<<std::setprecision(17)<<"scene,L,H,W,tolerance,estimate,reference512,reference_diff384_512,abs_error,relative_error,evaluations,leaves,depth_limited\n";
    std::cout<<std::setprecision(10)<<"Exp145 adaptive Duffy quadrature\n";
    for(size_t s=0;s<scenes.size();++s) {
        const double L=scenes[s][0],H=scenes[s][1],W=scenes[s][2],ref=duffy(L,H,W,q512);
        const double refDiff=std::fabs(ref-duffy(L,H,W,q384));
        for(double tol:{1e-6,1e-8,1e-10}) {
            const Integral a=adaptiveDuffy(L,H,W,tol,q8,q16);
            const double e=std::fabs(a.value-ref);
            csv<<s<<','<<L<<','<<H<<','<<W<<','<<tol<<','<<a.value<<','<<ref<<','<<refDiff<<','<<e<<','<<e/std::fabs(ref)
               <<','<<a.evaluations+192<<','<<a.leaves<<','<<a.depthLimited<<'\n';
            std::cout<<"scene="<<s<<" tol="<<tol<<" abs_error="<<e<<" rel_error="<<e/std::fabs(ref)
                     <<" evaluations="<<a.evaluations+192<<" leaves="<<a.leaves
                     <<" ref_diff384_512="<<refDiff<<" depth_limited="<<a.depthLimited<<"\n";
        }
    }
}
