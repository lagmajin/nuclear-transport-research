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
int main() {
    constexpr std::array<std::array<double,3>,10> scenes={{{1,1,1},{10,.01,1},{.01,10,1},
        {.01,.01,10},{10,10,.01},{1,1,100},{100,1,1},{1,100,1},{10,.1,.1},{.1,10,.1}}};
    const auto q64=gauss(64),q192=gauss(192),q256=gauss(256),q384=gauss(384);
    std::ofstream out("experiments/144-duffy-aspect-ratio-sweep/results/exp144.csv");
    if(!out)return 1;
    out<<std::setprecision(17)<<"scene,L,H,W,F384,F_reverse384,diff64_192,diff192_256,diff256_384,reciprocity_residual\n";
    std::cout<<std::setprecision(12)<<"Exp144 Duffy aspect ratio sweep\n";
    for(size_t i=0;i<scenes.size();++i){
        const double L=scenes[i][0],H=scenes[i][1],W=scenes[i][2];
        const double f=duffy(L,H,W,q384),r=duffy(H,L,W,q384);
        const double f192=duffy(L,H,W,q192),f256=duffy(L,H,W,q256);
        const double diff=std::fabs(f192-duffy(L,H,W,q64));
        const double diff2=std::fabs(f256-f192),diff3=std::fabs(f-f256);
        const double rec=std::fabs(L*W*f-H*W*r);
        out<<i<<','<<L<<','<<H<<','<<W<<','<<f<<','<<r<<','<<diff<<','<<diff2<<','<<diff3<<','<<rec<<'\n';
        std::cout<<"scene="<<i<<" L/H/W="<<L<<'/'<<H<<'/'<<W<<" F="<<f
                 <<" diff64_192="<<diff<<" diff192_256="<<diff2<<" diff256_384="<<diff3
                 <<" reciprocity="<<rec<<"\n";
    }
}
