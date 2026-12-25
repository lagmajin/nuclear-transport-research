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
static double score(double L,double H,double W,double tx,double tz,double td,const std::array<double,3>& a){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d,f=x*z*(W-d)/(pi*L*W*r2*r2),q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(2*L*H*W);return f/q;}
static double secondIntegrand(double L,double H,double W,double tx,double tz,double td,const std::array<double,3>& a){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d,f=x*z*(W-d)/(pi*L*W*r2*r2),q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(L*H*W);return 4*f*f/q*L*H*W;}
static double moment(double L,double H,double W,const std::array<double,3>& a,int n){const auto q=gauss01(n);const double sumA=a[0]+a[1]+a[2],p=sumA>1?std::min(1/(sumA-1),10.0):1;double sum=0;for(int m=0;m<3;++m)for(const auto&r:q)for(const auto&v:q)for(const auto&w:q){const double s=std::pow(r.x,p),ds=p*std::pow(r.x,p-1);std::array<double,3> t{};t[m]=s;t[(m+1)%3]=s*v.x;t[(m+2)%3]=s*w.x;sum+=r.w*v.w*w.w*ds*s*s*secondIntegrand(L,H,W,t[0],t[1],t[2],a);}return sum;}
static double draw(double L,double H,double W,const std::array<double,3>& a,std::mt19937_64& rng){const double tx=std::pow(u(rng),1/(1-a[0])),tz=std::pow(u(rng),1/(1-a[1])),td=std::pow(u(rng),1/(1-a[2]));return score(L,H,W,tx,tz,td,a);}
struct Model{const char* name;std::array<double,3> a;};
int main(){constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};constexpr std::array<Model,4> models={{{"sum_0.9_x",{.7,.1,.1}},{"sum_1.0_x",{.8,.1,.1}},{"sum_1.1_x",{.7,.2,.2}},{"sum_1.4_zd",{.2,.6,.6}}}};constexpr std::array<int,3> orders={24,48,96};constexpr int trials=300000;
    std::ofstream csv("experiments/176-anisotropic-second-moment/results/exp176-moments.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,model,alpha_x,alpha_z,alpha_d,sum_alpha,order,quadrature_second_moment,mc_mean,mc_sample_second_moment,predicted_finite\n";std::cout<<std::setprecision(10)<<"Exp176 anisotropic proposal second moment\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2];std::cout<<"scene="<<s<<'\n';for(size_t k=0;k<models.size();++k){const auto& m=models[k];const double sumA=m.a[0]+m.a[1]+m.a[2];Stats mc;for(int i=0;i<trials;++i){std::mt19937_64 rng(153000000ULL+s*10000000ULL+k*trials+i);mc.add(draw(L,H,W,m.a,rng));}const double mc2=mc.var()+mc.mean*mc.mean;std::cout<<"model="<<m.name<<" sum="<<sumA<<" predicted_finite="<<(sumA>1)<<" mc_second="<<mc2;
        for(int order:orders){const double q=moment(L,H,W,m.a,order);std::cout<<" q"<<order<<'='<<q;csv<<s<<','<<m.name<<','<<m.a[0]<<','<<m.a[1]<<','<<m.a[2]<<','<<sumA<<','<<order<<','<<q<<','<<mc.mean<<','<<mc2<<','<<(sumA>1)<<'\n';}std::cout<<'\n';}}
}
