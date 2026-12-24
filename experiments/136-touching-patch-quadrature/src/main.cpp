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
static double direct(double L,double H,double W,const std::vector<Node>& q) {
    double sum=0;
    for (const auto& a:q) for (const auto& b:q) for (const auto& c:q) {
        const double x=L*(1+a.x)/2, z=H*(1+b.x)/2, d=W*(1+c.x)/2;
        const double r2=x*x+z*z+d*d;
        sum+=a.w*b.w*c.w*x*z*(W-d)/(r2*r2);
    }
    return sum*(L*H*W/8)*2/(pi*L*W);
}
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
    constexpr std::array<std::array<double,3>,4> scenes={{{2,2,2},{4,0.2,1},{0.1,3,1},{1,1,8}}};
    std::cout << std::setprecision(12) << "Exp136 touching perpendicular patches\n";
    for (size_t s=0;s<scenes.size();++s) {
        const double L=scenes[s][0],H=scenes[s][1],W=scenes[s][2];
        const double ref=duffy(L,H,W,gauss(128));
        const double reverse=duffy(H,L,W,gauss(128));
        std::cout << "scene=" << s << " F=" << ref << " ref_diff="
                  << std::fabs(ref-duffy(L,H,W,gauss(64)))
                  << " exchange_recip_error=" << std::fabs(L*W*ref-H*W*reverse) << "\n";
        for (int n:{4,8,16,32,64}) {
            const auto q=gauss(n);
            const double a=direct(L,H,W,q), b=duffy(L,H,W,q);
            std::cout << "n=" << n << " direct=" << a << " direct_error=" << std::fabs(a-ref)
                      << " duffy=" << b << " duffy_error=" << std::fabs(b-ref)
                      << " evaluations=" << n*n*n << "/" << 3*n*n << "\n";
        }
    }
}
