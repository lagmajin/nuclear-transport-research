#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

struct Stats {
    long double sum=0,sq=0;
    int n=0;
    void add(double x){sum+=x; sq+=static_cast<long double>(x)*x; ++n;}
    double mean()const{return double(sum/n);}
    double var()const{return double((sq-sum*sum/n)/(n-1));}
    double z(double target)const{return (mean()-target)*std::sqrt(n/var());}
    double half()const{return 2.200985*std::sqrt(var()/n);}
};
using Clock=std::chrono::steady_clock;
static double ms(Clock::time_point start){
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}
static int pairs(const int (&budget)[3][2],bool direct){
    std::cout<<std::setprecision(13)<<"b,p,reset,seed,H,setup,transport,meanB,meanT,zB,zT,zDiff,varB,varT,varDiff,corr,needed,total\n";
    std::cerr<<std::setprecision(12)<<"b,independent,reset,delta,half95,varRatio,costRatio,corr,deltaCorrHalf95";
    if(direct) std::cerr<<",rmsIndependent,rmsReset";
    std::cerr<<'\n';
    for(int i=0;i<3;++i){
        Model m;
        m.b=i==0?0.113:i==1?0.15:0.237;
        Stats totals[2],change,vr,cr,cor[2],dc;
        double mse[2]{};
        int src=int(nodeIndex(m,8,8,8));
        for(int p=0;p<12;++p){
            double total[2],elapsed[2],variance[2],rho[2];
            for(int j=0;j<2;++j){
                int reset=(p+j)%2;
                const int H=budget[i][reset];
                auto start=Clock::now();
                auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
                std::vector<double> f(m.size()),r(m.size()),t(m.size()),rt(m.size());
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                for(int k=0;k<400;++k) jacobiStep(m,t,rt);
                double setup=ms(start);
                auto seed=2210000000ULL+i*10000000ULL+p*200000ULL+reset*100000ULL;
                if(direct) seed=3000000000ULL+i*50000000ULL+p*3000000ULL+reset*1500000ULL;
                Stats a,b,d;
                start=Clock::now();
                std::mt19937_64 ra(seed),rb(seed+1);
                for(int k=0;k<H;++k){
                    if(reset){
                        ra.seed(seed+k);
                        rb=ra;
                    }
                    double x=runHistory(ra,m,f,f,f[src],0.1,4,8,8,8).score;
                    double y=runHistory(rb,m,f,t,t[src],0.1,4,8,8,8).score;
                    a.add(x); b.add(y); d.add(y-x);
                }
                elapsed[reset]=ms(start);
                if(!reset && p==0){
                    auto check=runMc(m,f,f,1,H,seed-101,0.1,4,8,8,8);
                    if(std::abs(check.mean-a.mean())>1e-15) return 2;
                }
                variance[reset]=d.var();
                double needed=std::ceil(d.var()*1e12);
                total[reset]=setup+(direct?elapsed[reset]:elapsed[reset]*needed/H);
                mse[reset]+=d.var()/H;
                rho[reset]=(a.var()+b.var()-d.var())/(2*std::sqrt(a.var()*b.var()));
                if(!(needed>0 && std::abs(rho[reset])<=1)) return 3;
                totals[reset].add(total[reset]);
                cor[reset].add(rho[reset]);
                std::cout<<m.b<<','<<p<<','<<reset<<','<<seed<<','<<H<<','<<setup<<','<<elapsed[reset]
                         <<','<<a.mean()<<','<<b.mean()<<','<<a.z(t[src])<<','<<b.z(t[src])<<','<<d.z(0)
                         <<','<<a.var()<<','<<b.var()<<','<<d.var()<<','<<rho[reset]<<','<<needed<<','<<total[reset]<<'\n';
            }
            change.add(total[1]-total[0]);
            vr.add(variance[1]/variance[0]);
            cr.add(elapsed[1]/elapsed[0]*budget[i][0]/budget[i][1]);
            dc.add(rho[1]-rho[0]);
        }
        std::cerr<<m.b<<','<<totals[0].mean()<<','<<totals[1].mean()<<','<<change.mean()<<','<<change.half()
                 <<','<<vr.mean()<<','<<cr.mean()<<','<<cor[1].mean()<<','<<dc.half();
        if(direct) std::cerr<<','<<std::sqrt(mse[0]/12)<<','<<std::sqrt(mse[1]/12);
        std::cerr<<'\n';
    }
    return 0;
}
#ifndef PAIR_LIBRARY
int main(){
    constexpr int budget[3][2]={{100000,100000},{100000,100000},{100000,100000}};
    return pairs(budget,false);
}
#endif
