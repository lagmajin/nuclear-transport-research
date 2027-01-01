#define FIRST_LIBRARY
#include "../../223-window-first-action/src/main.cpp"

using Clock=std::chrono::steady_clock;
static double ms(Clock::time_point t){
    return std::chrono::duration<double,std::milli>(Clock::now()-t).count();
}

int main(){
    constexpr int n=12,H=100000;
    std::cout<<std::setprecision(14)<<"b,p,seed,H,skip,skipped,setup,transport,total,meanD,seD,zD\n";
    std::cerr<<std::setprecision(12)<<"b,matched,skipped,full,screen,diff,half95,ratio\n";
    for(int i=0;i<3;++i){
        Model m;
        m.b=i==0?0.113:i==1?0.15:0.237;
        double sum[2]{},sq=0;
        int skipped=0;
        for(int p=0;p<n;++p){
            const auto seed=2240000000ULL+i*10000000ULL+p*100000ULL;
            double total[2];
            Vec result[2]={Vec(H),Vec(H)};
            for(int l=0;l<2;++l){
                int skip=(p+l)%2;
                auto start=Clock::now();
                auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
                Vec f(m.size()),t(m.size()),r(m.size());
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                for(int k=0;k<400;++k) jacobiStep(m,t,r);
                auto src=nodeIndex(m,8,8,8);
                double setup=ms(start);
                int count=0;
                Stats s;
                for(int k=0;k<H;++k){
                    std::mt19937_64 a(seed+k);
                    double d=0;
                    if(skip && !first(a,m,f,t)) ++count;
                    else{
                        auto b=a;
                        double x=runHistory(a,m,f,f,f[src],0.1,4,8,8,8).score;
                        double y=runHistory(b,m,f,t,t[src],0.1,4,8,8,8).score;
                        d=y-x;
                    }
                    result[skip][k]=d;
                    s.add(d);
                }
                total[skip]=ms(start);
                skipped+=count;
                sum[skip]+=total[skip];
                double se=std::sqrt(double((s.sq-s.sum*s.sum/H)/(H-1))/H);
                std::cout<<m.b<<','<<p<<','<<seed<<','<<H<<','<<skip<<','<<count<<','<<setup<<','
                         <<total[skip]-setup<<','<<total[skip]<<','<<double(s.sum/H)<<','<<se<<','<<double(s.sum/H)/se<<'\n';
                if(!skip && p==0){
                    auto B=runMc(m,f,f,1,1,seed-101,0.1,4,8,8,8);
                    auto T=runMc(m,f,t,1,1,seed-101,0.1,4,8,8,8);
                    if(T.mean-B.mean!=result[0][0]) return 2;
                }
            }
            if(result[0]!=result[1]) return 3;
            sq+=(total[1]-total[0])*(total[1]-total[0]);
        }
        double d=(sum[1]-sum[0])/n;
        std::cerr<<m.b<<','<<n*H<<','<<skipped<<','<<sum[0]/n<<','<<sum[1]/n<<','<<d<<','
                 <<2.200985*std::sqrt((sq-n*d*d)/(n*(n-1)))<<','<<sum[1]/sum[0]<<'\n';
    }
}
