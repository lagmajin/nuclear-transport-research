#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

struct Stats {
    long double sum=0,sum2=0;
    int n=0;
    void add(double x){sum+=x; sum2+=static_cast<long double>(x)*x; ++n;}
    Stats without(const Stats& x)const{return {sum-x.sum,sum2-x.sum2,n-x.n};}
    double mean()const{return double(sum/n);}
    double ss()const{return double(sum2-sum*sum/n);}
    double se()const{return std::sqrt(ss()/n/(n-1));}
    double z(double truth)const{return (mean()-truth)/se();}
};
int main(){
    constexpr int budget[2][2]={{572273,650217},{402460,454255}};
    std::cout<<std::setprecision(14)<<"b,ref,seed,part,n,z,omitZ,omitSE,maxScore,maxSteps\n";
    std::cerr<<std::setprecision(14)<<"b,ref,seed,H,mean,se,z,maxW,peakIndex,peakSS,withoutPeakZ,withoutPeakSE,lowZ,highZ\n";
    for(int i=0;i<2;++i){
        Model m;
        m.b=i?0.237:0.113;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 1;
        std::vector<double> f(m.size()),h(m.size()),r(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,h,r);
        const auto src=nodeIndex(m,8,8,8);
        for(int ref:{0,1}){
            auto seed=218000202ULL+10000*i;
            int H=budget[i][ref];
            const auto& W=ref?h:f;
            auto check=runMc(m,f,W,1,H,seed-101,0.1,4,8,8,8);
            std::mt19937_64 rng(seed);
            Stats all,part[10],peak;
            double high[10]{},maxScore=0;
            long long steps[10]{};
            int index=-1;
            for(int k=0;k<H;++k){
                int j=k*10/H;
                auto x=runHistory(rng,m,f,W,W[src],0.1,4,8,8,8);
                all.add(x.score);
                part[j].add(x.score);
                high[j]=std::max(high[j],x.score);
                if(x.cost>steps[j]) steps[j]=x.cost;
                if(x.score>maxScore){maxScore=x.score; index=k;}
            }
            if(maxScore!=check.maxW || std::abs(check.mean-all.mean())>1e-15 ||
               std::abs(check.sd/std::sqrt(double(H))-all.se())>1e-17) return 2;
            peak.add(maxScore);
            double lo=INFINITY,hi=-INFINITY;
            for(int j=0;j<10;++j){
                Stats omit=all.without(part[j]);
                double z=omit.z(h[src]);
                lo=std::min(lo,z); hi=std::max(hi,z);
                std::cout<<m.b<<','<<ref<<','<<seed<<','<<j<<','<<part[j].n<<','<<part[j].z(h[src])
                         <<','<<z<<','<<omit.se()<<','<<high[j]<<','<<steps[j]<<'\n';
            }
            double d=maxScore-all.mean();
            std::cerr<<m.b<<','<<ref<<','<<seed<<','<<H<<','<<all.mean()<<','<<all.se()<<','<<all.z(h[src])
                     <<','<<maxScore<<','<<index<<','<<d*d/all.ss()<<','<<all.without(peak).z(h[src])
                     <<','<<all.without(peak).se()<<','<<lo<<','<<hi<<'\n';
        }
    }
}
