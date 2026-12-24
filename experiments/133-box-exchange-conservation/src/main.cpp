#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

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
static double reciprocity(const Matrix& f) {
    double e=0;
    for (int i=0;i<6;++i) for (int j=0;j<i;++j)
        e=std::max(e,std::fabs(faceArea(i)*f[i][j]-faceArea(j)*f[j][i]));
    return e;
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
static double micros(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count();
}
static double crossMse(const Matrix& f,const Matrix& a,const Matrix& b) {
    double s=0;
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) s+=(f[i][j]-a[i][j])*(f[i][j]-b[i][j])/36;
    return s;
}
int main() {
    constexpr int refN=16000000,trials=400;
    const auto refStart=std::chrono::steady_clock::now();
    const Matrix refA=trace(refN,133000001ULL),refB=trace(refN,133000002ULL);
    const double refUs=micros(refStart);
    double refNoise=0,refDiff=0;
    std::ofstream refs("experiments/133-box-exchange-conservation/results/exp133-reference.csv");
    std::ofstream raw("experiments/133-box-exchange-conservation/results/exp133-trials.csv");
    if (!refs || !raw) return 1;
    refs<<std::setprecision(17)<<"i,j,area_i,reference_a,reference_b,mean_se\n";
    raw<<std::setprecision(17)<<"rays_per_face,method,trial,cross_mse,row_error,reciprocity_error,trace_us,correction_us,iterations\n";
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
        const double p=0.5*(refA[i][j]+refB[i][j]);
        const double se=std::sqrt(p*(1-p)/(2*refN));
        refNoise+=se*se/36;
        refDiff+=(refA[i][j]-refB[i][j])*(refA[i][j]-refB[i][j])/36;
        refs<<i<<','<<j<<','<<faceArea(i)<<','<<refA[i][j]<<','<<refB[i][j]<<','<<se<<'\n';
    }
    std::cout<<std::setprecision(10)<<"Exp133 unequal box exchange conservation\n"
             <<"half_lengths=1.5/1/0.5 reference_rays_per_face_per_split="<<refN
             <<" reference_rms_se="<<std::sqrt(refNoise)
             <<" reference_split_rms_diff="<<std::sqrt(refDiff)<<" reference_us="<<refUs<<"\n";
    constexpr const char* names[]={"raw","symmetric","balanced"};
    for (int n:{16,64,256,1024}) {
        std::array<Stats,3> mse{},row{},rec{},time{},iterations{};
        std::array<std::array<std::array<Stats,6>,6>,3> elements{};
        double traceUs=0;
        for (int t=0;t<trials;++t) {
            auto start=std::chrono::steady_clock::now();
            const Matrix f=trace(n,133100000ULL+static_cast<std::uint64_t>(n)*1000+t);
            const double tu=micros(start);traceUs+=tu;
            start=std::chrono::steady_clock::now();
            const Matrix sym=symmetric(f);
            const double su=micros(start);
            start=std::chrono::steady_clock::now();
            const Balanced bal=balance(sym);
            const double bu=micros(start);
            const std::array<Matrix,3> methods={f,sym,bal.f};
            for (int m=0;m<3;++m) {
                const double e=crossMse(methods[m],refA,refB),re=rowError(methods[m]),
                    rc=reciprocity(methods[m]),us=m==0?0:m==1?su:su+bu;
                mse[m].add(e);row[m].add(re);rec[m].add(rc);time[m].add(us);
                iterations[m].add(m==2?bal.iterations:0);
                for (int i=0;i<6;++i) for (int j=0;j<6;++j) elements[m][i][j].add(methods[m][i][j]);
                raw<<n<<','<<names[m]<<','<<t<<','<<e<<','<<re<<','<<rc<<','<<tu<<','<<us<<','
                   <<(m==2?bal.iterations:0)<<'\n';
            }
        }
        for (int m=0;m<3;++m) {
            double bias2=0,variance=0;
            for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
                const double mean=elements[m][i][j].mean;
                bias2+=(mean-refA[i][j])*(mean-refB[i][j])/36;
                variance+=elements[m][i][j].var()/36;
            }
            std::cout<<"n="<<n<<" method="<<names[m]<<" cross_mse="<<mse[m].mean
                     <<" conditional_mse_se="<<mse[m].se()
                     <<" bias2_cross="<<bias2<<" variance="<<variance
                     <<" mean_max_row_error="<<row[m].mean
                     <<" mean_max_recip_error="<<rec[m].mean
                     <<" trace_us="<<traceUs/trials<<" correction_us="<<time[m].mean
                     <<" iterations="<<iterations[m].mean<<"\n";
        }
    }
}
