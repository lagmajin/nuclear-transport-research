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
static double score(double L,double H,double W,double tx,double tz,double td,const std::array<double,3>& a){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d;const double f=x*z*(W-d)/(pi*L*W*r2*r2);const double q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(2*L*H*W);return f/q;}
static double secondIntegrand(double L,double H,double W,double tx,double tz,double td,const std::array<double,3>& a){const double x=L*tx,z=H*tz,d=W*td,r2=x*x+z*z+d*d;const double f=x*z*(W-d)/(pi*L*W*r2*r2);const double q=(1-a[0])*(1-a[1])*(1-a[2])*std::pow(tx,-a[0])*std::pow(tz,-a[1])*std::pow(td,-a[2])/(L*H*W);return 4*f*f/q*L*H*W;}
static double moment(double L,double H,double W,const std::array<double,3>& a,int n){const auto q=gauss01(n);const double sumA=a[0]+a[1]+a[2],p=sumA>1?std::min(1/(sumA-1),10.0):1;double sum=0;for(int m=0;m<3;++m)for(const auto&r:q)for(const auto&v:q)for(const auto&w:q){const double s=std::pow(r.x,p),ds=p*std::pow(r.x,p-1);std::array<double,3> t{};t[m]=s;t[(m+1)%3]=s*v.x;t[(m+2)%3]=s*w.x;sum+=r.w*v.w*w.w*ds*s*s*secondIntegrand(L,H,W,t[0],t[1],t[2],a);}return sum;}
static double draw(double L,double H,double W,const std::array<double,3>& a,std::mt19937_64& rng){const double tx=std::pow(u(rng),1/(1-a[0])),tz=std::pow(u(rng),1/(1-a[1])),td=std::pow(u(rng),1/(1-a[2]));return score(L,H,W,tx,tz,td,a);}
struct Model{const char* name;std::array<double,3> a;};

// Exp179: held-out aspect-ratio generalization of the Exp178 parent-seed
// diagnostic. Functions, weights f/q, regularized quadrature, bit-uniform RNG
// and the independent-parent driver are copied verbatim from Exp178 (itself
// from Exp176/153); only the three geometries are unseen held-out values and
// the seed base/output paths change. Classification is unchanged: B for the
// iid positive-weight MC mechanism under finite E[W^2]; C descriptive for the
// CV / max W^2 share / z diagnostics and any held-out generalization claim;
// z is not a proven CLT gate or bound. This is an abstract geometry
// robustness check, NOT the 32x32 MG barrier/strength held-out of Issue #1/#2.
int main(){
 constexpr std::array<std::array<double,3>,3> geom={{{1,1,4},{2,2,0.5},{0.4,2.5,1.2}}};
 constexpr std::array<Model,4> models={{{"sum_0.9_x",{.7,.1,.1}},{"sum_1.0_x",{.8,.1,.1}},{"sum_1.1_x",{.7,.2,.2}},{"sum_1.4_zd",{.2,.6,.6}}}};
 constexpr int QORDER=96, TRIALS=100000, SEEDS=5;
 std::ofstream fs("experiments/179-heldout-edge-diagnostic/results/exp179-seed-moments.csv");
 if(!fs)return 1;
 fs<<std::setprecision(17)<<"scene,model,sum_alpha,seed,trials,mc_second_moment,mc_var,max_weight,min_weight,nonpos,nonfinite\n";
 std::ofstream fm("experiments/179-heldout-edge-diagnostic/results/exp179-summary.csv");
 if(!fm)return 2;
 fm<<std::setprecision(17)<<"scene,model,sum_alpha,sum_gt_1,quadrature96,pooled_mc_mean,between_seed_sd,seed_cv,pooled_mc_se,z_vs_quad96,max_weight,max_sq_frac,nonpos_total,nonfinite_total\n";
 std::cout<<std::setprecision(10)<<"Exp179 held-out geometry edge second-moment parent-seed CI and tail diagnostics\n";
 for(size_t s=0;s<geom.size();++s){
  const double L=geom[s][0],H=geom[s][1],W=geom[s][2];
  for(size_t k=0;k<models.size();++k){
   const auto& m=models[k];
   const double sumA=m.a[0]+m.a[1]+m.a[2];
   const double q96=moment(L,H,W,m.a,QORDER);
   double seedMean[SEEDS];
   double gMax=0,gSumW2=0; long gNp=0,gNf=0;
   for(int p=0;p<SEEDS;++p){
    // Mixed-radix injective parent-seed scheme: s*1e8, k*1e6, p*7919 (<1e6).
    std::mt19937_64 rng(179000000ULL+(unsigned long long)s*100000000ULL+(unsigned long long)k*1000000ULL+(unsigned long long)p*7919ULL+1ULL);
    Stats mc; double mx=0,mn=INFINITY,sw2=0; long np=0,nf=0;
    for(int i=0;i<TRIALS;++i){
     const double w=draw(L,H,W,m.a,rng);
     if(!std::isfinite(w))++nf;
     if(!(w>0.0))++np;
     mc.add(w);
     if(w>mx)mx=w;
     if(w<mn)mn=w;
     if(w>gMax)gMax=w;
     sw2+=w*w;
    }
    const double mc2=mc.var()+mc.mean*mc.mean;
    seedMean[p]=mc2;
    gSumW2+=sw2; gNp+=np; gNf+=nf;
    fs<<s<<','<<m.name<<','<<sumA<<','<<p<<','<<TRIALS<<','<<mc2<<','<<mc.var()<<','<<mx<<','<<mn<<','<<np<<','<<nf<<'\n';
    std::cout<<"h"<<s<<" "<<m.name<<" seed"<<p<<" mc2="<<mc2<<" max="<<mx<<" np="<<np<<" nf="<<nf<<'\n';
   }
   double pooled=0; for(int p=0;p<SEEDS;++p)pooled+=seedMean[p]; pooled/=SEEDS;
   double sd=0; for(int p=0;p<SEEDS;++p){const double d=seedMean[p]-pooled; sd+=d*d;} sd=std::sqrt(sd/(SEEDS-1));
   const double cv=sd/std::fabs(pooled);
   const double se=sd/std::sqrt((double)SEEDS);
   const double z=(pooled-q96)/se;
   const double maxsqfrac=(gSumW2>0.0)?gMax*gMax/gSumW2:0.0;
   fm<<s<<','<<m.name<<','<<sumA<<','<<(sumA>1?1:0)<<','<<q96<<','<<pooled<<','<<sd<<','<<cv<<','<<se<<','<<z<<','<<gMax<<','<<maxsqfrac<<','<<gNp<<','<<gNf<<'\n';
   std::cout<<"SUMMARY h"<<s<<" "<<m.name<<" q96="<<q96<<" pooled="<<pooled<<" sd="<<sd<<" cv="<<cv<<" z(desc)="<<z<<" maxsqfrac="<<maxsqfrac<<" nonpos="<<gNp<<" nonfin="<<gNf<<'\n';
  }
 }
 return 0;
}
