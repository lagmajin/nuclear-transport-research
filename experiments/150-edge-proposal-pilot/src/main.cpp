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
static double draw(double L,double H,double W,const Proposal& p,std::mt19937_64& rng){const double tx=std::pow(u(rng),1/(1-p.ax)),tz=std::pow(u(rng),1/(1-p.az)),td=std::pow(u(rng),1/(1-p.ad));const double x=L*tx,z=H*tz,ad=W*td,d=u(rng)<.5?-ad:ad,r2=x*x+z*z+d*d;const double pdf=(1-p.ax)*(1-p.az)*(1-p.ad)*std::pow(tx,-p.ax)*std::pow(tz,-p.az)*std::pow(td,-p.ad)/(2*L*H*W);return (x*z*(W-ad)/(pi*L*W*r2*r2))/pdf;}
static double estimate(double L,double H,double W,const Proposal& p,std::mt19937_64& rng,int n){Stats s;for(int i=0;i<n;++i)s.add(draw(L,H,W,p,rng));return s.mean;}
int main(){
    constexpr std::array<std::array<double,3>,3> geom={{{2,2,2},{4,.2,1},{.1,3,1}}};
    constexpr std::array<Proposal,8> ps={{{"balanced_0.5",.5,.5,.5},{"balanced_0.75",.75,.75,.75},{"x_heavy",.8,.2,.2},{"z_heavy",.2,.8,.2},{"d_heavy",.2,.2,.8},{"xz_heavy",.6,.6,.2},{"xd_heavy",.6,.2,.6},{"zd_heavy",.2,.6,.6}}};
    constexpr int trials=400,pilot_per=64,total=4096,holdout=total-pilot_per*static_cast<int>(ps.size());
    std::ofstream csv("experiments/150-edge-proposal-pilot/results/exp150-trials.csv");if(!csv)return 1;csv<<std::setprecision(17)<<"scene,method,trial,selected,estimate,reference,pilot_budget,holdout_budget\n";std::cout<<std::setprecision(10)<<"Exp150 edge proposal pilot selection\n";
    for(size_t s=0;s<geom.size();++s){const double L=geom[s][0],H=geom[s][1],W=geom[s][2],truth=duffy(L,H,W,gauss(128));std::cout<<"scene="<<s<<" reference="<<truth<<" ref_diff="<<std::fabs(truth-duffy(L,H,W,gauss(64)))<<'\n';std::array<Stats,ps.size()> fixed;std::vector<double> selected_estimates;std::array<int,ps.size()> chosen{};
        for(int t=0;t<trials;++t){std::array<Stats,ps.size()> pilotvar;for(size_t k=0;k<ps.size();++k){std::mt19937_64 rp(150000000ULL+s*10000000ULL+t*100ULL+k);for(int j=0;j<pilot_per;++j)pilotvar[k].add(draw(L,H,W,ps[k],rp));}
            size_t best=0;for(size_t k=1;k<ps.size();++k)if(pilotvar[k].var()<pilotvar[best].var())best=k;++chosen[best];
            std::mt19937_64 rh(151000000ULL+s*10000000ULL+t);double sum=0;for(int j=0;j<holdout;++j)sum+=draw(L,H,W,ps[best],rh);const double adapted=sum/holdout;selected_estimates.push_back(adapted);csv<<s<<",pilot_selected,"<<t<<','<<ps[best].name<<','<<adapted<<','<<truth<<','<<pilot_per*ps.size()<<','<<holdout<<'\n';
            for(size_t k=0;k<ps.size();++k){std::mt19937_64 rf(152000000ULL+s*10000000ULL+t*100ULL+k);const double e=estimate(L,H,W,ps[k],rf,total);fixed[k].add(e);csv<<s<<",fixed,"<<t<<','<<ps[k].name<<','<<e<<','<<truth<<",0,"<<total<<'\n';}
        }
        std::sort(selected_estimates.begin(),selected_estimates.end());Stats adapt;for(double e:selected_estimates)adapt.add(e-truth);std::cout<<"pilot_selected budget="<<pilot_per*ps.size()<<" holdout="<<holdout<<" rmse="<<std::sqrt(adapt.var()*(trials-1)/trials+adapt.mean*adapt.mean)<<" p99="<<selected_estimates[395]<<" choices=";for(int c:chosen)std::cout<<c<<',';std::cout<<'\n';
        for(size_t k=0;k<ps.size();++k)std::cout<<"fixed="<<ps[k].name<<" rmse="<<std::sqrt(fixed[k].var()*(trials-1)/trials+std::pow(fixed[k].mean-truth,2))<<'\n';
    }
}
