#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

constexpr double pi=3.14159265358979323846;
using Matrix=std::array<std::array<double,6>,6>;
struct Stats { int n=0; double mean=0,m2=0; void add(double x){++n;double d=x-mean;mean+=d/n;m2+=d*(x-mean);} double var()const{return n>1?m2/(n-1):0;} };
static double unif(std::mt19937_64& r){return (static_cast<double>(r()>>12)+0.5)/4503599627370496.0;}
static Matrix ref(double opp){
    Matrix f{};
    for(int i=0;i<6;++i)for(int j=0;j<6;++j)if(i!=j)f[i][j]=i/2==j/2?opp:(1-opp)/4;
    return f;
}
static Matrix symmetric(Matrix f){
    for(int i=0;i<6;++i)for(int j=0;j<i;++j)f[i][j]=f[j][i]=(f[i][j]+f[j][i])/2;
    return f;
}
static double rowError(const Matrix& f){
    double e=0;for(const auto& row:f){double s=0;for(double x:row)s+=x;e=std::max(e,std::fabs(s-1));}return e;
}
static Matrix balance(Matrix f){
    for(int it=0;it<1000&&rowError(f)>1e-12;++it){
        std::array<double,6>s{};
        for(int i=0;i<6;++i){double v=0;for(double x:f[i])v+=x;s[i]=v>0?1/std::sqrt(v):1;}
        for(int i=0;i<6;++i)for(int j=0;j<6;++j)f[i][j]*=s[i]*s[j];
    }
    return f;
}
static Matrix trace(int n,int method,std::mt19937_64& rng){
    Matrix f{};
    const int side=static_cast<int>(std::round(std::pow(n,0.25)));
    const std::array<std::array<int,4>,4> gens={{{1,3,5,7},{1,5,13,29},{1,7,31,127},{1,11,37,101}}};
    const std::array<int,4> mod={1,7,11,15};
    const auto& gen=gens[std::max(0,method-2)%4];
    const std::array<double,4> shift={unif(rng),unif(rng),unif(rng),unif(rng)};
    for(int face=0;face<6;++face){
        std::array<int,6> count{};
        for(int i=0;i<n;++i){
            std::array<double,4> q{};
            if(method==0){for(double& x:q)x=unif(rng);}
            else if(method==1){
                const int cell[4]={i%side,(i/side)%side,(i/(side*side))%side,i/(side*side*side)};
                for(int k=0;k<4;++k)q[k]=(cell[k]+unif(rng))/side;
            }else{
                for(int k=0;k<4;++k){
                    const int index=(i*gen[k]+mod[k])%n;
                    q[k]=std::fmod((static_cast<double>(index)+0.5)/n+shift[k],1.0);
                }
            }
            const int axis=face/2;const bool upper=face%2!=0;
            std::array<double,3> p{},v{};
            p[axis]=upper?1:-1;
            p[(axis+1)%3]=2*q[0]-1;p[(axis+2)%3]=2*q[1]-1;
            const double z=q[2],phi=2*pi*q[3],r=std::sqrt(z);
            v[axis]=(upper?-1:1)*std::sqrt(1-z);
            v[(axis+1)%3]=r*std::cos(phi);v[(axis+2)%3]=r*std::sin(phi);
            double nearest=1e300;int hit=-1;
            for(int k=0;k<3;++k)if(v[k]!=0){
                const double t=((v[k]>0?1.0:-1.0)-p[k])/v[k];
                if(t>0&&t<nearest){nearest=t;hit=2*k+(v[k]>0?1:0);}
            }
            if(hit>=0)++count[hit];
        }
        for(int j=0;j<6;++j)f[face][j]=static_cast<double>(count[j])/n;
    }
    return f;
}
static double mse(const Matrix& f,const Matrix& target){
    double e=0;for(int i=0;i<6;++i)for(int j=0;j<6;++j)e+=(f[i][j]-target[i][j])*(f[i][j]-target[i][j])/36;return e;
}
static double reciprocity(const Matrix& f){
    double e=0;for(int i=0;i<6;++i)for(int j=0;j<i;++j)e=std::max(e,std::fabs(f[i][j]-f[j][i]));return e;
}
int main(){
    constexpr int trials=400;const Matrix target=ref(0.1998248957);
    const char* names[]={"iid","jitter4d","lattice_1357","lattice_1_5_13_29","lattice_1_7_31_127","lattice_1_11_37_101"};
    std::ofstream csv("experiments/138-form-factor-lattice-vectors/results/exp138-trials.csv");
    if(!csv)return 1;
    csv<<std::setprecision(17)<<"n,sequence,constraint,trial,matrix_mse,row_error,reciprocity_error\n";
    std::cout<<std::setprecision(10)<<"Exp138 form-factor lattice vectors\n";
    for(int n:{256,4096})for(int method=0;method<6;++method){
        std::array<Stats,3> err,row,rec;
        for(int t=0;t<trials;++t){
            std::mt19937_64 rng(138000000ULL+n*1000ULL+method*400ULL+t);
            const Matrix raw=trace(n,method,rng),sym=symmetric(raw),bal=balance(sym);
            const std::array<Matrix,3> mats={raw,sym,bal};
            for(int c=0;c<3;++c){
                const double e=mse(mats[c],target),r=rowError(mats[c]),q=reciprocity(mats[c]);
                err[c].add(e);row[c].add(r);rec[c].add(q);
                csv<<n<<','<<names[method]<<','<<(c==0?"raw":c==1?"symmetric":"balanced")<<','
                   <<t<<','<<e<<','<<r<<','<<q<<'\n';
            }
        }
        for(int c=0;c<3;++c)
            std::cout<<"n="<<n<<" sequence="<<names[method]<<" constraint="
                     <<(c==0?"raw":c==1?"symmetric":"balanced")
                     <<" matrix_rmse="<<std::sqrt(err[c].mean)<<" mean_row_error="<<row[c].mean
                     <<" mean_recip_error="<<rec[c].mean<<'\n';
    }
}
