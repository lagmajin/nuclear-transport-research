#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

constexpr double pi=3.14159265358979323846;
struct Stats{int n=0;double mean=0,m2=0;void add(double x){++n;double d=x-mean;mean+=d/n;m2+=d*(x-mean);}double var()const{return n>1?m2/(n-1):0;}};
static double u(std::mt19937_64& r){return (static_cast<double>(r()>>12)+0.5)/4503599627370496.0;}
struct Node{double x,w;};
static std::vector<Node> gauss(int n){
    std::vector<Node> v(n);
    for(int i=0;i<(n+1)/2;++i){
        double z=std::cos(pi*(i+.75)/(n+.5)),d=0;
        for(int it=0;it<20;++it){
            double p=1,q=0;
            for(int j=1;j<=n;++j){double old=q;q=p;p=((2*j-1)*z*q-(j-1)*old)/j;}
            d=n*(z*p-q)/(z*z-1);double nz=z-p/d;
            if(std::fabs(nz-z)<2e-16){z=nz;break;}z=nz;
        }
        double w=2/((1-z*z)*d*d);v[i]={-z,w};v[n-1-i]={z,w};
    }return v;
}
static double duffy(double L,double H,double W,const std::vector<Node>& q){
    double sum=0;
    for(int m=0;m<3;++m)for(const auto&a:q)for(const auto&b:q){
        std::array<double,3> v{};v[m]=1;v[(m+1)%3]=(1+a.x)/2;v[(m+2)%3]=(1+b.x)/2;
        const double r2=L*L*v[0]*v[0]+H*H*v[1]*v[1]+W*W*v[2]*v[2];
        sum+=a.w*b.w*v[0]*v[1]*(1-v[2]/2)/(r2*r2);
    }return sum*L*L*H*H*W*W/(2*pi*L*W);
}
static double one(double L,double H,double W,int method,std::mt19937_64& rng,int n){
    double total=0;
    const int side=static_cast<int>(std::round(std::pow(n,.25)));
    for(int i=0;i<n;++i){
        std::array<double,4> q{};
        if(method==1){
            int c[4]={i%side,(i/side)%side,(i/(side*side))%side,i/(side*side*side)};
            for(int k=0;k<4;++k)q[k]=(c[k]+u(rng))/side;
        }else for(double& x:q)x=u(rng);
        if(method<2){
            const double x=L*q[0],ya=W*q[1],z=std::sqrt(q[2]),phi=2*pi*q[3];
            const double vx=std::sqrt(1-q[2])*std::cos(phi),vy=std::sqrt(1-q[2])*std::sin(phi);
            if(vx>=0)continue;
            const double t=x/-vx,zz=t*z,yy=ya+t*vy;
            if(zz>=0&&zz<=H&&yy>=0&&yy<=W)total+=1;
        }else if(method==2){
            const double x=L*q[0],ya=W*q[1],z=H*q[2],yb=W*q[3],d=yb-ya;
            const double r2=x*x+z*z+d*d;
            total+=L*W*H*W*x*z/(pi*r2*r2)/(L*W);
        }else{
            const double x=L*q[0]*q[0],z=H*q[1]*q[1],ad=W*q[2]*q[2];
            const double d=q[3]<.5 ? -ad : ad, r2=x*x+z*z+d*d;
            const double pdf=1/(2*L*q[0])*1/(2*H*q[1])*1/(4*W*q[2]);
            total+=(x*z*(W-ad)/(pi*L*W*r2*r2))/pdf;
        }
    }
    return total/n;
}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};
    constexpr int trials=400;
    const char* names[]={"ray_iid","ray_jitter4d","area_pair_iid","edge_singular_iid"};
    std::ofstream csv("experiments/146-edge-aware-form-factor-sampling/results/exp146-trials.csv");
    if(!csv)return 1;
    csv<<std::setprecision(17)<<"scene,n,method,trial,estimate,online_variance,reference\n";
    std::cout<<std::setprecision(10)<<"Exp146 edge-aware form-factor sampling\n";
    for(size_t s=0;s<geom.size();++s){
        const double L=geom[s][0],H=geom[s][1],W=geom[s][2],truth=duffy(L,H,W,gauss(128));
        std::cout<<"scene="<<s<<" reference="<<truth<<" ref_diff="<<std::fabs(truth-duffy(L,H,W,gauss(64)))<<"\n";
        for(int n:{256,4096})for(int method=0;method<4;++method){
            Stats errors;std::vector<double> estimates;int hits=0;
            for(int t=0;t<trials;++t){
                std::mt19937_64 rng(146000000ULL+s*10000000ULL+n*1000ULL+method*400ULL+t);
                const double estimate=one(L,H,W,method,rng,n);
                estimates.push_back(estimate);errors.add(estimate-truth);
                if(estimate>0)++hits;
                csv<<s<<','<<n<<','<<names[method]<<','<<t<<','<<estimate<<','
                   <<errors.var()/(errors.n?errors.n:1)<<','<<truth<<'\n';
            }
            std::sort(estimates.begin(),estimates.end());
            const double rmse=std::sqrt(errors.var()*(trials-1)/trials+errors.mean*errors.mean);
            std::cout<<"n="<<n<<" method="<<names[method]<<" bias="<<errors.mean<<" rmse="<<rmse
                     <<" sample_sd="<<std::sqrt(errors.var())<<" hit_trials="<<hits
                     <<" p99="<<estimates[395]<<" max="<<estimates.back()<<'\n';
        }
    }
}
