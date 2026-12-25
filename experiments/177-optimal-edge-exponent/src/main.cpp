#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

constexpr double pi=3.14159265358979323846;
struct Node{double x,w;};
static std::vector<Node> gauss01(int n){std::vector<Node> q(n);for(int i=0;i<(n+1)/2;++i){double z=std::cos(pi*(i+.75)/(n+.5)),d=0;for(int it=0;it<24;++it){double p=1,pm=0;for(int j=1;j<=n;++j){double old=pm;pm=p;p=((2*j-1)*z*pm-(j-1)*old)/j;}d=n*(z*p-pm)/(z*z-1);double nz=z-p/d;if(std::fabs(nz-z)<2e-16){z=nz;break;}z=nz;}double w=1/((1-z*z)*d*d);q[i]={(1-z)/2,w};q[n-1-i]={(1+z)/2,w};}return q;}
static double integrand(double L,double H,double W,double tx,double tz,double td,double alpha){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d,f=x*z*(W-d)/(pi*L*W*r2*r2),q=std::pow(1-alpha,3)*std::pow(tx*tz*td,-alpha)/(L*H*W);return 4*f*f/q*L*H*W;}
static double moment(double L,double H,double W,double alpha,int n){const auto q=gauss01(n);const double sumA=3*alpha,p=std::min(1/(sumA-1),10.0);double sum=0;for(int m=0;m<3;++m)for(const auto&r:q)for(const auto&v:q)for(const auto&w:q){const double s=std::pow(r.x,p),ds=p*std::pow(r.x,p-1);std::array<double,3> t{};t[m]=s;t[(m+1)%3]=s*v.x;t[(m+2)%3]=s*w.x;sum+=r.w*v.w*w.w*ds*s*s*integrand(L,H,W,t[0],t[1],t[2],alpha);}return sum;}
int main(){constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};std::ofstream csv("experiments/177-optimal-edge-exponent/results/exp177-sweep.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,alpha,second_moment_order48,second_moment_order96\n";std::cout<<std::setprecision(10)<<"Exp177 deterministic edge exponent optimization\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2];double best=INFINITY,bestA=0;std::cout<<"scene="<<s<<'\n';for(int i=0;i<=50;++i){const double alpha=.50+.005*i,m48=moment(L,H,W,alpha,48),m96=moment(L,H,W,alpha,96);csv<<s<<','<<alpha<<','<<m48<<','<<m96<<'\n';if(m96<best){best=m96;bestA=alpha;}std::cout<<"alpha="<<alpha<<" m48="<<m48<<" m96="<<m96<<'\n';}std::cout<<"best_alpha="<<bestA<<" min_second_moment="<<best<<'\n';}}
