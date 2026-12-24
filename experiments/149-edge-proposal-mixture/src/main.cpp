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
static double qpdf(double tx,double tz,double td,const Proposal& p,double L,double H,double W){const double bx=1-p.ax,bz=1-p.az,bd=1-p.ad;return bx*bz*bd*std::pow(tx,-p.ax)*std::pow(tz,-p.az)*std::pow(td,-p.ad)/(2*L*H*W);}
static double one(double L,double H,double W,const std::vector<Proposal>& ps,std::mt19937_64& rng,int n){double total=0;const double count=static_cast<double>(ps.size());
    for(int i=0;i<n;++i){const size_t k=std::min(ps.size()-1,static_cast<size_t>(u(rng)*count));const auto& p=ps[k];const double tx=std::pow(u(rng),1/(1-p.ax)),tz=std::pow(u(rng),1/(1-p.az)),td=std::pow(u(rng),1/(1-p.ad));const double x=L*tx,z=H*tz,ad=W*td,d=u(rng)<.5?-ad:ad,r2=x*x+z*z+d*d;
        double pdf=0;for(const auto& q:ps)pdf+=qpdf(tx,tz,td,q,L,H,W)/count;
        const double f=x*z*(W-ad)/(pi*L*W*r2*r2);total+=f/pdf;
    }return total/n;
}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};
    const std::vector<std::pair<const char*,std::vector<Proposal>>> methods={
        {"balanced_0.5",{{"b",.5,.5,.5}}},{"balanced_0.75",{{"b",.75,.75,.75}}},
        {"d_heavy",{{"d",.2,.2,.8}}},{"zd_heavy",{{"zd",.2,.6,.6}}},
        {"mix_three",{{"x",.8,.2,.2},{"z",.2,.8,.2},{"d",.2,.2,.8}}},
        {"mix_four",{{"x",.8,.2,.2},{"z",.2,.8,.2},{"d",.2,.2,.8},{"b",.5,.5,.5}}}
    };constexpr int trials=400,n=4096;
    std::ofstream csv("experiments/149-edge-proposal-mixture/results/exp149-trials.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,n,method,trial,estimate,reference\n";std::cout<<std::setprecision(10)<<"Exp149 edge proposal mixture MIS\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2],truth=duffy(L,H,W,gauss(128));std::cout<<"scene="<<s<<" reference="<<truth<<" ref_diff="<<std::fabs(truth-duffy(L,H,W,gauss(64)))<<'\n';
        for(size_t k=0;k<methods.size();++k){Stats errors;std::vector<double> estimates;for(int t=0;t<trials;++t){std::mt19937_64 rng(149000000ULL+s*1000000ULL+k*1000ULL+t);const double estimate=one(L,H,W,methods[k].second,rng,n);estimates.push_back(estimate);errors.add(estimate-truth);csv<<s<<','<<n<<','<<methods[k].first<<','<<t<<','<<estimate<<','<<truth<<'\n';}
            std::sort(estimates.begin(),estimates.end());const double rmse=std::sqrt(errors.var()*(trials-1)/trials+errors.mean*errors.mean);std::cout<<"method="<<methods[k].first<<" bias="<<errors.mean<<" rmse="<<rmse<<" sd="<<std::sqrt(errors.var())<<" p99="<<estimates[395]<<" max="<<estimates.back()<<'\n';}
    }
}
