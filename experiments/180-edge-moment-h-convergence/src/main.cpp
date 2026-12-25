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
struct Case{double L,H,W; int k; const char* tag;};

// Exp180: H-scaling parent-seed convergence / tail-dominance probe for the
// Exp178/179 flagged edge second-moment cells. Estimator, weights f/q, positive
// support, regularized order-96 quadrature and bit-uniform RNG are copied
// verbatim from Exp176/178/179; only the driver (targeted cases x two H levels
// x independent parent seeds) is new. B for the iid positive-weight MC mechanism
// under finite E[W^2]; the H-convergence / z / CV / max W2 share interpretation
// is DESCRIPTIVE (C), not a proven CLT gate, bound, or boundary proof. The
// regularized quadrature is a C reference; MC-quad gap is not adjudicated.
int main(){
 constexpr std::array<Model,4> models={{{"sum_0.9_x",{.7,.1,.1}},{"sum_1.0_x",{.8,.1,.1}},{"sum_1.1_x",{.7,.2,.2}},{"sum_1.4_zd",{.2,.6,.6}}}};
 constexpr Case cases[4]={
  {0.1,3,1,0,"thin_zlong_a0.9_corner"},
  {0.1,3,1,3,"thin_zlong_a1.4_stable"},
  {4,.2,1,0,"xlong_thinz_a0.9_spike"},
  {0.4,2.5,1.2,2,"heldout_mixed_a1.1_miss"}};
 constexpr int QORDER=96, SEEDS=5, NCASES=4;
 constexpr int HLEVEL[2]={100000,600000};
 const char* HNAME[2]={"H100k","H600k"};
 std::ofstream fh("experiments/180-edge-moment-h-convergence/results/exp180-seed-history.csv");
 if(!fh)return 1;
 fh<<std::setprecision(17)<<"tag,L,H,W,model,sum_alpha,h_level,trials,seed,mc_second_moment,mc_var,max_weight,min_weight,nonpos,nonfinite\n";
 std::ofstream fm("experiments/180-edge-moment-h-convergence/results/exp180-h-convergence-summary.csv");
 if(!fm)return 2;
 fm<<std::setprecision(17)<<"tag,L,H,W,model,sum_alpha,h_level,trials_per_seed,seeds,quadrature96,pooled_mc_mean,between_seed_sd,seed_cv,pooled_mc_se,z_vs_quad96,max_weight,max_sq_frac,nonpos_total,nonfinite_total\n";
 std::cout<<std::setprecision(10)<<"Exp180 edge second-moment H-scaling parent-seed convergence\n";
 for(int cid=0;cid<NCASES;++cid){
  const Case& c=cases[cid];
  const auto& m=models[c.k];
  const double L=c.L,H=c.H,W=c.W;
  const double sumA=m.a[0]+m.a[1]+m.a[2];
  const double q96=moment(L,H,W,m.a,QORDER);
  for(int hl=0;hl<2;++hl){
   const int TRIALS=HLEVEL[hl];
   double seedMean[SEEDS];
   double gMax=0,gSumW2=0; long gNp=0,gNf=0;
   for(int p=0;p<SEEDS;++p){
    // Injective parent-seed scheme: cid*1e7, h_level*1e6, p*7919 (<1e6).
    std::mt19937_64 rng(180000000ULL+(unsigned long long)cid*10000000ULL+(unsigned long long)hl*1000000ULL+(unsigned long long)p*7919ULL+1ULL);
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
    fh<<c.tag<<','<<L<<','<<H<<','<<W<<','<<m.name<<','<<sumA<<','<<HNAME[hl]<<','<<TRIALS<<','<<p<<','<<mc2<<','<<mc.var()<<','<<mx<<','<<mn<<','<<np<<','<<nf<<'\n';
    std::cout<<c.tag<<" "<<HNAME[hl]<<" seed"<<p<<" H="<<TRIALS<<" mc2="<<mc2<<" max="<<mx<<" np="<<np<<" nf="<<nf<<'\n';
   }
   double pooled=0; for(int p=0;p<SEEDS;++p)pooled+=seedMean[p]; pooled/=SEEDS;
   double sd=0; for(int p=0;p<SEEDS;++p){const double d=seedMean[p]-pooled; sd+=d*d;} sd=std::sqrt(sd/(SEEDS-1));
   const double cv=sd/std::fabs(pooled);
   const double se=sd/std::sqrt((double)SEEDS);
   const double z=(pooled-q96)/se;
   const double maxsqfrac=(gSumW2>0.0)?gMax*gMax/gSumW2:0.0;
   fm<<c.tag<<','<<L<<','<<H<<','<<W<<','<<m.name<<','<<sumA<<','<<HNAME[hl]<<','<<TRIALS<<','<<SEEDS<<','<<q96<<','<<pooled<<','<<sd<<','<<cv<<','<<se<<','<<z<<','<<gMax<<','<<maxsqfrac<<','<<gNp<<','<<gNf<<'\n';
   std::cout<<"SUMMARY "<<c.tag<<" "<<HNAME[hl]<<" q96="<<q96<<" pooled="<<pooled<<" sd="<<sd<<" cv="<<cv<<" z(desc)="<<z<<" maxsqfrac="<<maxsqfrac<<" nonpos="<<gNp<<" nonfin="<<gNf<<'\n';
  }
 }
 std::cout<<"===EXP180_RUN_DONE===\n";
 return 0;
}
