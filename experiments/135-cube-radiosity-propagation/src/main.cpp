#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <limits>
constexpr double pi=3.14159265358979323846;
static double u(std::mt19937_64& rng) {
    return (static_cast<double>(rng()>>12)+0.5)/4503599627370496.0;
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

using Vector=std::array<double,6>;
static bool solve(Matrix a, Vector b, Vector& x) {
    for (int k=0;k<6;++k) {
        int pivot=k;
        for (int i=k+1;i<6;++i) if (std::fabs(a[i][k])>std::fabs(a[pivot][k])) pivot=i;
        if (std::fabs(a[pivot][k])<1e-15) return false;
        std::swap(a[k],a[pivot]); std::swap(b[k],b[pivot]);
        for (int i=k+1;i<6;++i) {
            const double q=a[i][k]/a[k][k];
            for (int j=k;j<6;++j) a[i][j]-=q*a[k][j];
            b[i]-=q*b[k];
        }
    }
    for (int i=5;i>=0;--i) {
        double z=b[i]; for (int j=i+1;j<6;++j) z-=a[i][j]*x[j];
        x[i]=z/a[i][i];
    }
    return true;
}
static Matrix systemMatrix(const Matrix& f,double rho) {
    Matrix a{};
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) a[i][j]=(i==j?1.0:0.0)-rho*f[i][j];
    return a;
}
// Nonnegative symmetric matrices have a Perron root equal to their largest eigenvalue.
static double perronSym(const Matrix& f) {
    Vector x={1,1,1,1,1,1}; double lambda=0;
    for (int it=0;it<300;++it) {
        Vector y{};
        for (int i=0;i<6;++i) for (int j=0;j<6;++j) y[i]+=f[i][j]*x[j];
        double scale=*std::max_element(y.begin(),y.end());
        if (scale==0) return 0;
        for (double& z:y) z/=scale;
        x=y; lambda=scale;
    }
    return lambda;
}
static double conditionInf(const Matrix& a) {
    double an=0; Vector invRows{};
    for (int i=0;i<6;++i) {
        double sum=0; for (double z:a[i]) sum+=std::fabs(z); an=std::max(an,sum);
        Vector e{},x{}; e[i]=1;
        if (!solve(a,e,x)) return std::numeric_limits<double>::infinity();
        for (int j=0;j<6;++j) invRows[j]+=std::fabs(x[j]);
    }
    return an * *std::max_element(invRows.begin(),invRows.end());
}
struct Aggregate {
    int n=0, unstable=0, failed=0, negative=0;
    double rel2=0, energy=0, energy2=0, cond=0;
    Vector sum{};
};
int main() {
    // Closed form for two equal aligned parallel unit squares separated by one side length.
    const double X=1, Y=1;
    const double opp=2/(pi*X*Y)*(0.5*std::log((1+X*X)*(1+Y*Y)/(1+X*X+Y*Y))
        +X*std::sqrt(1+Y*Y)*std::atan(X/std::sqrt(1+Y*Y))
        +Y*std::sqrt(1+X*X)*std::atan(Y/std::sqrt(1+X*X))
        -X*std::atan(X)-Y*std::atan(Y));
    const double adj=(1-opp)/4;
    Matrix exact{};
    for (int i=0;i<6;++i) for (int j=0;j<6;++j)
        exact[i][j]=i==j?0:(i/2==j/2?opp:adj);
    const std::array<Vector,3> emissions={{{1,1,1,1,1,1},{1,0,0,0,0,0},{1,0,0.4,0,0,0}}};
    const char* names[]={"raw","symmetric","balanced"};
    std::ofstream raw("experiments/135-cube-radiosity-propagation/results/exp135-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"rays_per_face,trial,method,rho,emission,relative_error,energy_residual,condition,unstable,negative,failed\n";
    std::cout<<std::setprecision(9)<<"Exp135 opp="<<opp<<" adj="<<adj<<"\n";
    for (int n:{16,64,256,1024}) {
        for (double rho:{0.2,0.8,0.98,0.9995}) {
            std::array<std::array<Aggregate,3>,3> agg{};
            std::array<Vector,3> truth{};
            for (int e=0;e<3;++e) if (!solve(systemMatrix(exact,rho),emissions[e],truth[e])) return 2;
            for (int t=0;t<400;++t) {
                std::mt19937_64 rng(135000000ULL+n*1000ULL+t);
                const Matrix f=trace(n,rng), sym=symmetric(f), bal=balance(sym);
                const std::array<Matrix,3> methods={f,sym,bal};
                for (int m=0;m<3;++m) {
                    const auto a=systemMatrix(methods[m],rho);
                    const double cond=conditionInf(a);
                    const bool unstable=rho*(m==0?1:perronSym(methods[m]))>=1;
                    for (int e=0;e<3;++e) {
                        auto& ag=agg[m][e]; ++ag.n; ag.unstable+=unstable; ag.cond+=cond;
                        Vector b{};
                        const bool ok=solve(a,emissions[e],b);
                        if (!ok) { ++ag.failed; raw<<n<<','<<t<<','<<names[m]<<','<<rho<<','<<e<<",nan,nan,"<<cond<<','<<unstable<<",0,1\n"; continue; }
                        double err2=0,norm2=0,sum=0,emit=0;
                        bool negative=false;
                        for (int i=0;i<6;++i) {
                            const double d=b[i]-truth[e][i];
                            err2+=d*d; norm2+=truth[e][i]*truth[e][i];
                            sum+=b[i]; emit+=emissions[e][i]; ag.sum[i]+=b[i];
                            negative|=b[i]<-1e-10;
                        }
                        const double rel=std::sqrt(err2/norm2);
                        const double energy=(emit-(1-rho)*sum)/emit;
                        ag.negative+=negative; ag.rel2+=rel*rel; ag.energy+=energy; ag.energy2+=energy*energy;
                        raw<<n<<','<<t<<','<<names[m]<<','<<rho<<','<<e<<','<<rel<<','<<energy<<','<<cond
                           <<','<<unstable<<','<<negative<<",0\n";
                    }
                }
            }
            for (int m=0;m<3;++m) for (int e=0;e<3;++e) {
                const auto& a=agg[m][e]; const int valid=a.n-a.failed;
                double bias2=0,norm2=0;
                for (int i=0;i<6;++i) {
                    const double d=a.sum[i]/valid-truth[e][i]; bias2+=d*d; norm2+=truth[e][i]*truth[e][i];
                }
                std::cout<<"n="<<n<<" rho="<<rho<<" method="<<names[m]<<" emission="<<e
                         <<" rel_rmse="<<std::sqrt(a.rel2/valid)<<" rel_bias="<<std::sqrt(bias2/norm2)
                         <<" energy_mean="<<a.energy/valid<<" energy_rms="<<std::sqrt(a.energy2/valid)
                         <<" mean_cond_inf="<<a.cond/a.n<<" unstable="<<a.unstable
                         <<" negative="<<a.negative<<" failed="<<a.failed<<"\n";
            }
        }
    }
}
