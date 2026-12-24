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

using Matrix=std::array<std::array<double,6>,6>;
static Matrix trace(int n,std::mt19937_64& rng) {
    Matrix f{};
    for (int face=0;face<6;++face) for (int i=0;i<n;++i) {
        const int axis=face/2, side=face%2;
        std::array<double,3> p{},v{};
        p[axis]=side ? 1 : -1;
        p[(axis+1)%3]=2*u(rng)-1; p[(axis+2)%3]=2*u(rng)-1;
        const double z=u(rng), phi=2*pi*u(rng), r=std::sqrt(z);
        v[axis]=(side ? -1 : 1)*std::sqrt(1-z);
        v[(axis+1)%3]=r*std::cos(phi); v[(axis+2)%3]=r*std::sin(phi);
        double nearest=1e300; int hit=-1;
        for (int k=0;k<3;++k) if (v[k]!=0) {
            const double t=((v[k]>0 ? 1.0 : -1.0)-p[k])/v[k];
            if (t>0 && t<nearest) { nearest=t; hit=2*k+(v[k]>0 ? 1 : 0); }
        }
        if (hit>=0) f[face][hit]+=1.0/n;
    }
    return f;
}
static Matrix symmetric(Matrix f) {
    for (int i=0;i<6;++i) for (int j=0;j<i;++j)
        f[i][j]=f[j][i]=(f[i][j]+f[j][i])/2;
    return f;
}
static double rowError(const Matrix& f) {
    double e=0;
    for (const auto& row:f) {
        double sum=0; for (double x:row) sum+=x;
        e=std::max(e,std::fabs(sum-1));
    }
    return e;
}
static Matrix balance(Matrix f) {
    for (int it=0;it<1000 && rowError(f)>1e-12;++it) {
        std::array<double,6> s{};
        for (int i=0;i<6;++i) {
            double sum=0; for (double x:f[i]) sum+=x;
            s[i]=sum>0 ? 1/std::sqrt(sum) : 1;
        }
        for (int i=0;i<6;++i) for (int j=0;j<6;++j) f[i][j]*=s[i]*s[j];
    }
    return f;
}
int main() {
    const Scene opposite{{-1,1,-1,1},{-1,1,-1,1},2};
    const double opp=reference(opposite,gauss(128)), adj=(1-opp)/4;
    const char* names[]={"raw","symmetric","balanced"};
    std::ofstream raw("experiments/132-cube-exchange-conservation/results/exp132-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "rays_per_face,method,trial,matrix_mse,row_error,reciprocity_error,opposite_bias\n";
    std::cout << std::setprecision(10) << "Exp132 cube exchange conservation opp=" << opp << " adj=" << adj << "\n";
    for (int n:{16,64,256,1024}) {
        std::array<Stats,3> mse,rows,recips,oppBias;
        for (int t=0;t<400;++t) {
            std::mt19937_64 rng(132000000ULL+n*1000ULL+t);
            const Matrix f=trace(n,rng), sym=symmetric(f), bal=balance(sym);
            const std::array<Matrix,3> methods={f,sym,bal};
            for (int m=0;m<3;++m) {
                double e=0,rec=0,ob=0;
                for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
                    const double target=i==j ? 0 : i/2==j/2 ? opp : adj;
                    e+=(methods[m][i][j]-target)*(methods[m][i][j]-target)/36;
                    rec=std::max(rec,std::fabs(methods[m][i][j]-methods[m][j][i]));
                    if (i!=j && i/2==j/2) ob+=(methods[m][i][j]-opp)/6;
                }
                const double row=rowError(methods[m]);
                mse[m].add(e); rows[m].add(row); recips[m].add(rec); oppBias[m].add(ob);
                raw << n << ',' << names[m] << ',' << t << ',' << e << ',' << row << ',' << rec << ',' << ob << '\n';
            }
        }
        for (int m=0;m<3;++m)
            std::cout << "n=" << n << " method=" << names[m] << " matrix_rmse=" << std::sqrt(mse[m].mean)
                      << " mean_max_row_error=" << rows[m].mean << " mean_max_recip_error=" << recips[m].mean
                      << " opposite_bias=" << oppBias[m].mean << " bias_se=" << std::sqrt(oppBias[m].var()/400) << "\n";
    }
}
