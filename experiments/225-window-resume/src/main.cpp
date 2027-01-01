#define WINDOW_KERNEL_ONLY
#define WINDOW_WEIGHTED_START
#include "../../200-wintref-baseb/src/main.cpp"

using Vec=std::vector<double>;
using Engine=std::mt19937_64;
using Clock=std::chrono::steady_clock;
struct Pair {WalkOut B,T;};

static Pair resume(Engine& rng,const Model& m,const Vec& f,const Vec& t,
                   std::uint64_t alternateSeed=0){
    std::uniform_real_distribution<double> u(0,1);
    const auto src=nodeIndex(m,8,8,8);
    int x=8,y=8,z=8;
    long long steps=0;
    double w=1;
    for(;;){
        ++steps;
        double imp[6],sum=0;
        long long dst[6]{};
        for(int d=0;d<6;++d){
            int s=stepResolve(m,x,y,z,d,dst[d]);
            if(s==0) dst[d]=-1;
            else if(s!=1) std::abort();
            imp[d]=s?f[dst[d]]:1;
            sum+=imp[d];
        }
        double r=u(rng)*sum,cum=0;
        int d=0;
        for(;d<5;++d){
            cum+=imp[d];
            if(r<cum) break;
        }
        w*=m.s(x,y);
        double q=imp[d]/sum;
        if(!(q>=1e-12 && q<=1-1e-12)) std::abort();
        w*=(1./6)/q;
        auto j=dst[d];
        if(j<0) return {{w,steps},{w,steps}};
        x=int(j%m.gx)+1; y=int(j/m.gx%m.gy)+1; z=int(j/(m.gx*m.gy))+1;
        double a=w*f[j]/f[src],b=w*t[j]/t[src];
        if(a>=0.1 && a<=4 && b>=0.1 && b<=4) continue;
        auto finish=[&](const Vec& W,double pred,Engine& engine){
            WalkOut result{0,steps};
            double weight=w;
            int children=1;
            if(pred>4){
                children=std::min(64,int(std::ceil(pred/4)));
                weight/=children;
            }else if(pred<0.1){
                double prob=pred/0.1;
                if(u(engine)>=prob) return result;
                weight/=prob;
            }
            for(int k=0;k<children;++k){
                auto child=runHistory(engine,m,f,W,W[src],0.1,4,x,y,z,weight,result.score);
                result.score=child.score;
                result.cost+=child.cost;
            }
            return result;
        };
        auto other=alternateSeed?Engine(alternateSeed):rng;
        return {finish(f,a,rng),finish(t,b,other)};
    }
}

#ifndef RESUME_LIBRARY
int main(){
    constexpr int n=12,H=100000;
    std::cout<<std::setprecision(13)<<"b,p,seed,H,mode,setup,total,scoreMismatch,costMismatch,maxError\n";
    std::cerr<<std::setprecision(12)<<"b,full,resume,diff,half95,ratio\n";
    for(int i=0;i<3;++i){
        Model m;
        m.b=i==0?0.113:i==1?0.15:0.237;
        double sum[2]{},sq=0;
        for(int p=0;p<n;++p){
            auto seed=2250000000ULL+i*10000000ULL+p*100000ULL;
            std::vector<Pair> out[2]={std::vector<Pair>(H),std::vector<Pair>(H)};
            double setup[2],total[2];
            for(int l=0;l<2;++l){
                int mode=(p+l)%2;
                auto start=Clock::now();
                auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
                Vec f(m.size()),t(m.size()),r(m.size());
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                for(int k=0;k<400;++k) jacobiStep(m,t,r);
                auto src=nodeIndex(m,8,8,8);
                setup[mode]=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                for(int k=0;k<H;++k){
                    Engine a(seed+k);
                    if(mode) out[mode][k]=resume(a,m,f,t);
                    else{
                        auto b=a;
                        out[mode][k]={runHistory(a,m,f,f,f[src],0.1,4,8,8,8),
                                      runHistory(b,m,f,t,t[src],0.1,4,8,8,8)};
                    }
                }
                total[mode]=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                sum[mode]+=total[mode];
                if(!mode && p==0 && runMc(m,f,f,1,1,seed-101,0.1,4,8,8,8).mean!=out[0][0].B.score) return 2;
            }
            double maxError=0;
            int score=0,cost=0;
            for(int k=0;k<H;++k) for(auto field:{&Pair::B,&Pair::T}){
                auto a=out[0][k].*field,b=out[1][k].*field;
                score+=a.score!=b.score;
                cost+=a.cost!=b.cost;
                maxError=std::max(maxError,std::abs(a.score-b.score));
            }
            for(int mode=0;mode<2;++mode)
                std::cout<<m.b<<','<<p<<','<<seed<<','<<H<<','<<mode<<','<<setup[mode]<<','<<total[mode]
                         <<','<<score<<','<<cost<<','<<maxError<<'\n';
            if(score || cost || !std::isfinite(maxError)) return 3;
            sq+=(total[1]-total[0])*(total[1]-total[0]);
        }
        double d=(sum[1]-sum[0])/n;
        std::cerr<<m.b<<','<<sum[0]/n<<','<<sum[1]/n<<','<<d<<','
                 <<2.200985*std::sqrt((sq-n*d*d)/(n*(n-1)))<<','<<sum[1]/sum[0]<<'\n';
    }
}
#endif
