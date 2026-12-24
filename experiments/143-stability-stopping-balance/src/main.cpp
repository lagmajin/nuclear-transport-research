#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

constexpr double pi=3.14159265358979323846;
constexpr std::array<double,3> half={1.5,1.0,0.5};
using Matrix=std::array<std::array<double,6>,6>;
static double u(std::mt19937_64& rng) {
    return (static_cast<double>(rng()>>12)+0.5)/4503599627370496.0;
}
static double faceArea(int face) {
    const int a=face/2;
    return 4*half[(a+1)%3]*half[(a+2)%3];
}
struct Stats {
    int n=0; double mean=0,m2=0;
    void add(double x) { ++n; const double d=x-mean; mean+=d/n; m2+=d*(x-mean); }
    double var() const { return n>1 ? m2/(n-1) : 0; }
    double se() const { return std::sqrt(std::max(0.0,var()/n)); }
};
static Matrix trace(int n,std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    Matrix f{};
    for (int face=0;face<6;++face) {
        std::array<std::uint64_t,6> counts{};
        const int axis=face/2,side=face%2;
        for (int i=0;i<n;++i) {
            std::array<double,3> p{},v{};
            p[axis]=(side?1:-1)*half[axis];
            const int a=(axis+1)%3,b=(axis+2)%3;
            p[a]=(2*u(rng)-1)*half[a];p[b]=(2*u(rng)-1)*half[b];
            const double z=u(rng),phi=2*pi*u(rng),r=std::sqrt(z);
            v[axis]=(side?-1:1)*std::sqrt(1-z);
            v[a]=r*std::cos(phi);v[b]=r*std::sin(phi);
            double nearest=1e300;int hit=-1;
            for (int k=0;k<3;++k) if (v[k]!=0) {
                const double t=((v[k]>0?half[k]:-half[k])-p[k])/v[k];
                if (t>0 && t<nearest) { nearest=t;hit=2*k+(v[k]>0?1:0); }
            }
            if (hit>=0) ++counts[hit];
        }
        for (int j=0;j<6;++j) f[face][j]=static_cast<double>(counts[j])/n;
    }
    return f;
}
static double rowError(const Matrix& f) {
    double e=0;
    for (const auto& row:f) {
        double sum=0;for (double v:row) sum+=v;
        e=std::max(e,std::fabs(sum-1));
    }
    return e;
}
using Vector=std::array<double,6>;
static bool solve(Matrix a,Vector b,Vector& x) {
    for(int k=0;k<6;++k) {
        int p=k;for(int i=k+1;i<6;++i)if(std::fabs(a[i][k])>std::fabs(a[p][k]))p=i;
        if(std::fabs(a[p][k])<1e-15)return false;
        std::swap(a[k],a[p]);std::swap(b[k],b[p]);
        for(int i=k+1;i<6;++i){const double q=a[i][k]/a[k][k];for(int j=k;j<6;++j)a[i][j]-=q*a[k][j];b[i]-=q*b[k];}
    }
    for(int i=5;i>=0;--i){double z=b[i];for(int j=i+1;j<6;++j)z-=a[i][j]*x[j];x[i]=z/a[i][i];}
    return true;
}
static Matrix system(const Matrix& f,double rho) {
    Matrix a{};for(int i=0;i<6;++i)for(int j=0;j<6;++j)a[i][j]=(i==j?1.0:0.0)-rho*f[i][j];return a;
}
static double relativeError(const Matrix& f,const Matrix& truth,double rho,const Vector& e) {
    Vector a{},b{};if(!solve(system(f,rho),e,a)||!solve(system(truth,rho),e,b))return 1e300;
    double x=0,y=0;for(int i=0;i<6;++i){x+=(a[i]-b[i])*(a[i]-b[i]);y+=b[i]*b[i];}return std::sqrt(x/y);
}
static double maxRowSum(const Matrix& f) {
    double m=0;for(const auto& row:f){double s=0;for(double v:row)s+=v;m=std::max(m,s);}return m;
}
static std::pair<Matrix,int> balanceUntilStable(const Matrix& sym,double rho) {
    Matrix e{};for(int i=0;i<6;++i)for(int j=0;j<6;++j)e[i][j]=faceArea(i)*sym[i][j];
    int it=0;
    for(;it<2000;++it) {
        Matrix f{};for(int i=0;i<6;++i)for(int j=0;j<6;++j)f[i][j]=e[i][j]/faceArea(i);
        if(rho*maxRowSum(f)<1-1e-10)return {f,it};
        std::array<double,6> s{};
        for(int i=0;i<6;++i){double sum=0;for(double v:e[i])sum+=v;s[i]=sum>0?std::sqrt(faceArea(i)/sum):1;}
        for(int i=0;i<6;++i)for(int j=0;j<6;++j)e[i][j]*=s[i]*s[j];
    }
    Matrix f{};for(int i=0;i<6;++i)for(int j=0;j<6;++j)f[i][j]=e[i][j]/faceArea(i);
    return {f,it};
}



// E_ij = A_i F_ij is the symmetric exchange area.
static Matrix symmetric(const Matrix& f) {
    Matrix out=f;
    for (int i=0;i<6;++i) for (int j=0;j<i;++j) {
        const double e=0.5*(faceArea(i)*f[i][j]+faceArea(j)*f[j][i]);
        out[i][j]=e/faceArea(i);out[j][i]=e/faceArea(j);
    }
    return out;
}
struct Balanced { Matrix f; int iterations; };
static Balanced balance(const Matrix& sym) {
    Matrix e{};
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) e[i][j]=faceArea(i)*sym[i][j];
    int it=0;
    for (;it<2000;++it) {
        std::array<double,6> scale{};
        double err=0;
        for (int i=0;i<6;++i) {
            double sum=0;for (double v:e[i]) sum+=v;
            err=std::max(err,std::fabs(sum/faceArea(i)-1));
            scale[i]=sum>0?std::sqrt(faceArea(i)/sum):1;
        }
        if (err<1e-12) break;
        for (int i=0;i<6;++i) for (int j=0;j<6;++j) e[i][j]*=scale[i]*scale[j];
    }
    Matrix f{};
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) f[i][j]=e[i][j]/faceArea(i);
    return {f,it};
}
static Matrix balanceFull(const Matrix& sym,int& it) {
    const Balanced b=balance(sym);it=b.iterations;return b.f;
}


struct Node { double x,w; };
static std::vector<Node> gauss(int n) {
    std::vector<Node> q(n);
    for(int i=0;i<(n+1)/2;++i) {
        double z=std::cos(pi*(i+.75)/(n+.5)),d=0;
        for(int k=0;k<20;++k) {
            double p=1,r=0;
            for(int j=1;j<=n;++j){const double old=r;r=p;p=((2*j-1)*z*r-(j-1)*old)/j;}
            d=n*(z*p-r)/(z*z-1);const double next=z-p/d;
            if(std::fabs(next-z)<2e-16){z=next;break;}z=next;
        }
        const double w=2/((1-z*z)*d*d);q[i]={-z,w};q[n-1-i]={z,w};
    }
    return q;
}
static double oppositeExchange(double h,double a,double b,const std::vector<Node>& q) {
    double sum=0;
    for(const auto& x:q)for(const auto& y:q) {
        const double dx=a*(x.x+1)/2,dy=b*(y.x+1)/2;
        const double r2=h*h+dx*dx+dy*dy;
        sum+=x.w*y.w*(a-dx)*(b-dy)*h*h/(pi*r2*r2);
    }
    return a*b*sum;
}
static double adjacentExchange(double lu,double lv,double lc,const std::vector<Node>& q) {
    double sum=0;
    for(int m=0;m<3;++m)for(const auto& a:q)for(const auto& b:q) {
        std::array<double,3> v{};v[m]=1;v[(m+1)%3]=(a.x+1)/2;v[(m+2)%3]=(b.x+1)/2;
        const double r2=lu*lu*v[0]*v[0]+lv*lv*v[1]*v[1]+lc*lc*v[2]*v[2];
        sum+=a.w*b.w*v[0]*v[1]*(1-v[2]/2)/(r2*r2);
    }
    return lu*lu*lv*lv*lc*lc*sum/(2*pi);
}
static Matrix exactMatrix(const std::vector<Node>& q) {
    Matrix f{};
    for(int i=0;i<6;++i)for(int j=0;j<i;++j) {
        const int a=i/2,b=j/2;double exchange=0;
        if(a==b) {
            const int p=(a+1)%3,r=(a+2)%3;
            exchange=oppositeExchange(2*half[a],2*half[p],2*half[r],q);
        } else {
            const int c=3-a-b;
            exchange=adjacentExchange(2*half[a],2*half[b],2*half[c],q);
        }
        f[i][j]=exchange/faceArea(i);f[j][i]=exchange/faceArea(j);
    }
    return f;
}

int main() {
    constexpr int trials=400;
    const Matrix exact=exactMatrix(gauss(64));
    const Vector emission={1,0,0,0,0,0};
    const char* names[]={"symmetric","stability_bound","full"};
    std::ofstream csv("experiments/143-stability-stopping-balance/results/exp143-trials.csv");
    if(!csv)return 1;
    csv<<std::setprecision(17)<<"n,rho,method,trial,iterations,relative_error,energy_residual,row_sum_max,stability_bound,unstable,negative\n";
    std::cout<<std::setprecision(10)<<"Exp143 stability based balancing stop\n";
    for(int n:{16,64,256,1024})for(double rho:{0.8,0.98,0.9995}) {
        std::array<Stats,3> err{},energy{},row{},steps{};
        std::array<int,3> unstable{},negative{},boundFail{};
        for(int t=0;t<trials;++t) {
            const Matrix raw=trace(n,143000000ULL+n*1000ULL+t),sym=symmetric(raw);
            int fullN=0;const Matrix full=balanceFull(sym,fullN);
            const auto stopped=balanceUntilStable(sym,rho);
            const std::array<Matrix,3> matrices={sym,stopped.first,full};
            const std::array<int,3> iterations={0,stopped.second,fullN};
            for(int m=0;m<3;++m) {
                const double rowsum=maxRowSum(matrices[m]),bound=rho*rowsum;
                Vector b{};const bool ok=solve(system(matrices[m],rho),emission,b);
                const double re=ok?relativeError(matrices[m],exact,rho,emission):1e300;
                double emitted=0,exit=0;bool neg=false;
                for(int i=0;i<6&&ok;++i){emitted+=faceArea(i)*emission[i];exit+=faceArea(i)*b[i];neg|=b[i]<-1e-10;}
                const double en=ok?(emitted-(1-rho)*exit)/emitted:std::numeric_limits<double>::infinity();
                const bool un=bound>=1;
                err[m].add(re*re);energy[m].add(en*en);row[m].add(rowError(matrices[m]));steps[m].add(iterations[m]);
                unstable[m]+=un;negative[m]+=neg;boundFail[m]+=bound>=1;
                csv<<n<<','<<rho<<','<<names[m]<<','<<t<<','<<iterations[m]<<','<<re<<','<<en<<','
                   <<rowsum<<','<<bound<<','<<un<<','<<neg<<'\n';
            }
        }
        for(int m=0;m<3;++m)
            std::cout<<"n="<<n<<" rho="<<rho<<" method="<<names[m]
                     <<" rel_rmse="<<std::sqrt(err[m].mean)<<" rms_energy="<<std::sqrt(energy[m].mean)
                     <<" mean_row_error="<<row[m].mean<<" mean_steps="<<steps[m].mean
                     <<" bound_fail="<<boundFail[m]<<" unstable="<<unstable[m]<<" negative="<<negative[m]<<"\n";
    }
}
