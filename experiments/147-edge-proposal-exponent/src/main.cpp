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
    for(int i=0;i<(n+1)/2;++i){double z=std::cos(pi*(i+.75)/(n+.5)),d=0;for(int it=0;it<20;++it){double p=1,q=0;for(int j=1;j<=n;++j){double old=q;q=p;p=((2*j-1)*z*q-(j-1)*old)/j;}d=n*(z*p-q)/(z*z-1);double nz=z-p/d;if(std::fabs(nz-z)<2e-16){z=nz;break;}z=nz;}double w=2/((1-z*z)*d*d);v[i]={-z,w};v[n-1-i]={z,w};}return v;
}
static double duffy(double L,double H,double W,const std::vector<Node>& q){double sum=0;for(int m=0;m<3;++m)for(const auto&a:q)for(const auto&b:q){std::array<double,3> v{};v[m]=1;v[(m+1)%3]=(1+a.x)/2;v[(m+2)%3]=(1+b.x)/2;const double r2=L*L*v[0]*v[0]+H*H*v[1]*v[1]+W*W*v[2]*v[2];sum+=a.w*b.w*v[0]*v[1]*(1-v[2]/2)/(r2*r2);}return sum*L*L*H*H*W*W/(2*pi*L*W);}
static double one(double L,double H,double W,double alpha,std::mt19937_64& rng,int n){
    const double beta=1-alpha;double total=0;
    for(int i=0;i<n;++i){const double ux=u(rng),uz=u(rng),ud=u(rng),us=u(rng);const double tx=std::pow(ux,1/beta),tz=std::pow(uz,1/beta),td=std::pow(ud,1/beta);const double x=L*tx,z=H*tz,ad=W*td,d=us<.5?-ad:ad,r2=x*x+z*z+d*d;
        const double pdf=std::pow(beta,3)*std::pow(tx*tz*td,-alpha)/(2*L*H*W);
        const double f=x*z*(W-ad)/(pi*L*W*r2*r2);total+=f/pdf;
    }return total/n;
}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};
    constexpr std::array<double,6> alphas={{0,.25,1.0/3.0,.4,.5,.75}};constexpr int trials=400;
    std::ofstream csv("experiments/147-edge-proposal-exponent/results/exp147-trials.csv");if(!csv)return 1;
    csv<<std::setprecision(17)<<"scene,n,alpha,trial,estimate,reference\n";std::cout<<std::setprecision(10)<<"Exp147 edge proposal exponent\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2],truth=duffy(L,H,W,gauss(128));std::cout<<"scene="<<s<<" reference="<<truth<<" ref_diff="<<std::fabs(truth-duffy(L,H,W,gauss(64)))<<'\n';
        for(int n:{256,4096})for(size_t ai=0;ai<alphas.size();++ai){const double alpha=alphas[ai];Stats errors;std::vector<double> estimates;
            for(int t=0;t<trials;++t){std::mt19937_64 rng(147000000ULL+s*10000000ULL+n*1000ULL+ai*400ULL+t);const double estimate=one(L,H,W,alpha,rng,n);estimates.push_back(estimate);errors.add(estimate-truth);csv<<s<<','<<n<<','<<alpha<<','<<t<<','<<estimate<<','<<truth<<'\n';}
            std::sort(estimates.begin(),estimates.end());const double rmse=std::sqrt(errors.var()*(trials-1)/trials+errors.mean*errors.mean);std::cout<<"n="<<n<<" alpha="<<alpha<<" bias="<<errors.mean<<" rmse="<<rmse<<" sample_sd="<<std::sqrt(errors.var())<<" p99="<<estimates[395]<<" max="<<estimates.back()<<'\n';
        }
    }
}
