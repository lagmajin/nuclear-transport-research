#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

using Vec=std::vector<double>;
// Replay just the common prefix. Stop before the first window decision.
static int first(std::mt19937_64 rng,const Model& m,const Vec& f,const Vec& t){
    std::uniform_real_distribution<double> u(0,1);
    const auto src=nodeIndex(m,8,8,8);
    int x=8,y=8,z=8;
    double w=1;
    for(;;){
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
        auto j=dst[d];
        if(j<0) return 0;
        w*=m.s(x,y);
        double q=imp[d]/sum;
        if(!(q>=1e-12 && q<=1-1e-12)) std::abort();
        w*=(1./6)/q;
        auto action=[&](const Vec& W){
            double v=w*W[j]/W[src];
            return v>4?1:v<0.1?2:0;
        };
        int a=3*action(f)+action(t);
        if(a) return a;
        x=int(j%m.gx)+1;
        y=int(j/m.gx%m.gy)+1;
        z=int(j/(m.gx*m.gy))+1;
    }
}
struct Stats {
    int n=0,changed=0;
    long double sum=0,sq=0;
    void add(double d){++n; changed+=d!=0; sum+=d; sq+=d*d;}
};
#ifndef FIRST_LIBRARY
int main(){
    constexpr int H=100000;
    const char* label[]={"none","split","rr"};
    std::cout<<std::setprecision(14)<<"b,p,seed,actionB,actionT,n,changed,sumD,sumD2,share\n";
    std::cerr<<std::setprecision(13)<<"b,p,seed,H,meanB,meanT,varDiff,zDiff\n";
    for(int i=0;i<3;++i){
        Model m;
        m.b=i==0?0.113:i==1?0.15:0.237;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 1;
        Vec f(m.size()),t(m.size()),r(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,t,r);
        auto src=nodeIndex(m,8,8,8);
        for(int p=0;p<12;++p){
            auto seed=2210000000ULL+i*10000000ULL+p*200000ULL+100000ULL;
            Stats groups[9],all;
            long double x=0,y=0;
            for(int k=0;k<H;++k){
                std::mt19937_64 a(seed+k),b=a;
                int j=first(a,m,f,t);
                auto B=runHistory(a,m,f,f,f[src],0.1,4,8,8,8);
                auto T=runHistory(b,m,f,t,t[src],0.1,4,8,8,8);
                if(!j && (B.cost!=T.cost || B.score!=T.score)) return 2;
                if(k==0 && runMc(m,f,f,1,1,seed-101,0.1,4,8,8,8).mean!=B.score) return 3;
                x+=B.score; y+=T.score;
                all.add(T.score-B.score);
                groups[j].add(T.score-B.score);
            }
            for(int j=0;j<9;++j){
                auto g=groups[j];
                std::cout<<m.b<<','<<p<<','<<seed<<','<<label[j/3]<<','<<label[j%3]<<','<<g.n<<','
                         <<g.changed<<','<<g.sum<<','<<g.sq<<','<<g.sq/all.sq<<'\n';
            }
            double var=double((all.sq-all.sum*all.sum/H)/(H-1));
            std::cerr<<m.b<<','<<p<<','<<seed<<','<<H<<','<<double(x/H)<<','<<double(y/H)<<','
                     <<var<<','<<double(all.sum/H)*std::sqrt(H/var)<<'\n';
        }
    }
}
#endif
