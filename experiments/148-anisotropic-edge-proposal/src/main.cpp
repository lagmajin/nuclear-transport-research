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
static std::vector<Node> gauss(int n){std::vector<Node> v(n);for(int i=0;i<(n+1)/2;++i){double z=std::cos(pi*(i+.75)/(n+.5)),d=0;for(int it=0;it<20;++it){double p=1,q=0;for(int j=1;j<=n;++j){double old=q;q=p;p=((2*j-1)*z*q-(j-1)*old)/j;}d=n*(z*p-q)/(z*z-1);double nz=z-p/d;if(std::fabs(nz-z)<2e-16){z=nz;break;}z=nz;}double w=2/((1-z*z)*d*d);v[i]={-z,w};v[n-1-i]={z,w};}return v;}
static double duffy(double L,double H,double W,const std::vector<Node>& q){double sum=0;for(int m=0;m<3;++m)for(const auto&a:q)for(const auto&b:q){std::array<double,3> v{};v[m]=1;v[(m+1)%3]=(1+a.x)/2;v[(m+2)%3]=(1+b.x)/2;const double r2=L*L*v[0]*v[0]+H*H*v[1]*v[1]+W*W*v[2]*v[2];sum+=a.w*b.w*v[0]*v[1]*(1-v[2]/2)/(r2*r2);}return sum*L*L*H*H*W*W/(2*pi*L*W);}
struct Proposal{const char* name;double ax,az,ad;};
static double one(double L,double H,double W,const Proposal& p,std::mt19937_64& rng,int n){double total=0;const double bx=1-p.ax,bz=1-p.az,bd=1-p.ad;
    for(int i=0;i<n;++i){const double tx=std::pow(u(rng),1/bx),tz=std::pow(u(rng),1/bz),td=std::pow(u(rng),1/bd);const double x=L*tx,z=H*tz,ad=W*td,d=u(rng)<.5?-ad:ad,r2=x*x+z*z+d*d;
        const double pdf=bx*bz*bd*std::pow(tx,-p.ax)*std::pow(tz,-p.az)*std::pow(td,-p.ad)/(2*L*H*W);
        const double f=x*z*(W-ad)/(pi*L*W*r2*r2);total+=f/pdf;
    }return total/n;
}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};
    constexpr std::array<Proposal,9> ps={{{"uniform",0,0,0},{"balanced_0.5",.5,.5,.5},{"x_heavy",.8,.2,.2},{"z_heavy",.2,.8,.2},{"d_heavy",.2,.2,.8},{"xz_heavy",.6,.6,.2},{"xd_heavy",.6,.2,.6},{"zd_heavy",.2,.6,.6},{"balanced_0.75",.75,.75,.75}}};constexpr int trials=400,n=4096;
    std::ofstream csv("experiments/148-anisotropic-edge-proposal/results/exp148-trials.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,n,proposal,alpha_x,alpha_z,alpha_d,trial,estimate,reference\n";std::cout<<std::setprecision(10)<<"Exp148 anisotropic edge proposal\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2],truth=duffy(L,H,W,gauss(128));std::cout<<"scene="<<s<<" reference="<<truth<<" ref_diff="<<std::fabs(truth-duffy(L,H,W,gauss(64)))<<'\n';
        for(size_t k=0;k<ps.size();++k){Stats errors;std::vector<double> estimates;for(int t=0;t<trials;++t){std::mt19937_64 rng(148000000ULL+s*1000000ULL+k*1000ULL+t);const double estimate=one(L,H,W,ps[k],rng,n);estimates.push_back(estimate);errors.add(estimate-truth);csv<<s<<','<<n<<','<<ps[k].name<<','<<ps[k].ax<<','<<ps[k].az<<','<<ps[k].ad<<','<<t<<','<<estimate<<','<<truth<<'\n';}
            std::sort(estimates.begin(),estimates.end());const double rmse=std::sqrt(errors.var()*(trials-1)/trials+errors.mean*errors.mean);std::cout<<"proposal="<<ps[k].name<<" sum_alpha="<<ps[k].ax+ps[k].az+ps[k].ad<<" bias="<<errors.mean<<" rmse="<<rmse<<" sd="<<std::sqrt(errors.var())<<" p99="<<estimates[395]<<" max="<<estimates.back()<<'\n';}
    }
}
