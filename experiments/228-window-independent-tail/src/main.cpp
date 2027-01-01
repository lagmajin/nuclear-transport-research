#define RESUME_LIBRARY
#include "../../225-window-resume/src/main.cpp"

struct Stats {
    int n=0;
    long double mean=0,sq=0;
    void add(double x){
        ++n;
        long double d=x-mean;
        mean+=d/n;
        sq+=d*(x-mean);
    }
    double var()const{return double(sq/(n-1));}
    double z(double truth=0)const{return double(mean-truth)*std::sqrt(n/var());}
    double half()const{return 2.200985*std::sqrt(var()/n);}
};
int main(){
    constexpr int H=100000;
    std::cout<<std::setprecision(13)<<"b,p,seed,independent,setup,mc,varB,varT,varDiff,zB,zT,zD,total\n";
    std::cerr<<std::setprecision(12)<<"b,commonVar,independentVar,deltaVar,halfVar,commonMs,independentMs,deltaMs,halfMs\n";
    for(int i=0;i<3;++i){
        Model m;
        m.b=i==0?0.113:i==1?0.15:0.237;
        Stats var[2],times[2],diffVar,diffMs;
        for(int p=0;p<12;++p){
            auto seed=2280000000ULL+i*10000000ULL+p*100000ULL;
            double v[2],total[2];
            Vec saved(H);
            for(int l=0;l<2;++l){
                int alt=(p+l)%2;
                auto start=Clock::now();
                auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
                Vec f(m.size()),t(m.size()),r(m.size());
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                for(int k=0;k<400;++k) jacobiStep(m,t,r);
                auto ready=Clock::now();
                Stats B,T,D;
                for(int k=0;k<H;++k){
                    Engine rng(seed+k);
                    auto pair=resume(rng,m,f,t,alt?seed+k+100000000ULL:0);
                    if(!l) saved[k]=pair.B.score;
                    else if(saved[k]!=pair.B.score) return 2;
                    B.add(pair.B.score); T.add(pair.T.score); D.add(pair.T.score-pair.B.score);
                }
                auto end=Clock::now();
                using Ms=std::chrono::duration<double,std::milli>;
                double setup=Ms(ready-start).count(),mc=Ms(end-ready).count();
                auto src=nodeIndex(m,8,8,8);
                if(p==0 && runMc(m,f,f,1,1,seed-101,0.1,4,8,8,8).mean!=saved[0]) return 3;
                v[alt]=D.var();
                total[alt]=setup+std::ceil(v[alt]*1e12)*mc/H;
                var[alt].add(v[alt]); times[alt].add(total[alt]);
                std::cout<<m.b<<','<<p<<','<<seed<<','<<alt<<','<<setup<<','<<mc<<','<<B.var()<<','
                         <<T.var()<<','<<D.var()<<','<<B.z(t[src])<<','<<T.z(t[src])<<','<<D.z()<<','<<total[alt]<<'\n';
            }
            diffVar.add(v[1]-v[0]); diffMs.add(total[1]-total[0]);
        }
        std::cerr<<m.b<<','<<var[0].mean<<','<<var[1].mean<<','<<diffVar.mean<<','<<diffVar.half()<<','
                 <<times[0].mean<<','<<times[1].mean<<','<<diffMs.mean<<','<<diffMs.half()<<'\n';
    }
}
