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
static std::vector<Node> gauss01(int n){std::vector<Node> q(n);for(int i=0;i<(n+1)/2;++i){double z=std::cos(pi*(i+.75)/(n+.5)),d=0;for(int it=0;it<24;++it){double p=1,pm=0;for(int j=1;j<=n;++j){double old=pm;pm=p;p=((2*j-1)*z*pm-(j-1)*old)/j;}d=n*(z*p-pm)/(z*z-1);double nz=z-p/d;if(std::fabs(nz-z)<2e-16){z=nz;break;}z=nz;}double w=1/((1-z*z)*d*d);q[i]={(1-z)/2,w};q[n-1-i]={(1+z)/2,w};}return q;}
static double integrand(double L,double H,double W,double tx,double tz,double td,const std::array<double,3>& a){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d;const double f=x*z*(W-d)/(pi*L*W*r2*r2);const double q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(L*H*W);return 4*f*f/q*L*H*W;}
static double moment(double L,double H,double W,const std::array<double,3>& a,int n){const auto q=gauss01(n);const double sumA=a[0]+a[1]+a[2],p=sumA>1?std::min(1.0/(sumA-1.0),10.0):1.0;double sum=0;for(int m=0;m<3;++m)for(const auto&r:q)for(const auto&v:q)for(const auto&w:q){const double s=std::pow(r.x,p),ds=p*std::pow(r.x,p-1);std::array<double,3> t{};t[m]=s;t[(m+1)%3]=s*v.x;t[(m+2)%3]=s*w.x;sum+=r.w*v.w*w.w*ds*s*s*integrand(L,H,W,t[0],t[1],t[2],a);}return sum;}
static double draw(double L,double H,double W,const std::array<double,3>& a,std::mt19937_64& rng){const double tx=std::pow(u(rng),1/(1-a[0])),tz=std::pow(u(rng),1/(1-a[1])),td=std::pow(u(rng),1/(1-a[2]));const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d;const double f=x*z*(W-d)/(pi*L*W*r2*r2),q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(2*L*H*W);return f/q;}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};constexpr std::array<double,5> alphas={{.25,1.0/3.0,.4,.5,.75}};constexpr int trials=300000;
    std::ofstream csv("experiments/152-edge-second-moment/results/exp152-moments.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,alpha,order,quadrature_second_moment,mc_mean,mc_sample_second_moment,finite_theory\n";std::cout<<std::setprecision(10)<<"Exp152 edge proposal second moment\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2];std::cout<<"scene="<<s<<'\n';for(double alpha:alphas){const std::array<double,3> a={alpha,alpha,alpha};const bool finite=3*alpha>1;std::array<double,3> qv{};for(size_t k=0;k<qv.size();++k)qv[k]=moment(L,H,W,a,std::array<int,3>{24,48,96}[k]);Stats mc;for(int i=0;i<trials;++i){std::mt19937_64 rng(152000000ULL+s*10000000ULL+static_cast<unsigned long long>(alpha*10000)*trials+i);mc.add(draw(L,H,W,a,rng));}std::cout<<"alpha="<<alpha<<" finite="<<finite<<" q24="<<qv[0]<<" q48="<<qv[1]<<" q96="<<qv[2]<<" mc_mean="<<mc.mean<<" mc_second="<<mc.var()+mc.mean*mc.mean<<'\n';for(size_t k=0;k<qv.size();++k)csv<<s<<','<<alpha<<','<<std::array<int,3>{24,48,96}[k]<<','<<qv[k]<<','<<mc.mean<<','<<mc.var()+mc.mean*mc.mean<<','<<finite<<'\n';}}
}
