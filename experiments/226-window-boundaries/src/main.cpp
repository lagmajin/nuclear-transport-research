#define RESUME_LIBRARY
#include "../../225-window-resume/src/main.cpp"
#include <limits>

static double pred(double g,double w,double c){return g*w/c;}
static double tune(double g,double c,double threshold,int side){
    double w=c*threshold/g;
    for(int i=0;i<16;++i){
        double y=pred(g,w,c);
        if((side<0 && y<threshold) || (side>0 && y>threshold) || (side==0 && y==threshold)) return w;
        w=std::nextafter(w,(side<0 || (side==0 && y>threshold))?0.:INFINITY);
    }
    return 0;
}

int main(){
    Model m;
    auto cs=certScan(m,0.95);
    if(cs.mCert<0) return 1;
    Vec f(m.size()),h(m.size()),r(m.size());
    for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
    for(int k=0;k<400;++k) jacobiStep(m,h,r);
    auto src=nodeIndex(m,8,8,8);
    long long dst[6]{};
    double sum=0,g[6]{};
    for(int d=0;d<6;++d){
        if(stepResolve(m,8,8,8,d,dst[d])!=1) return 2;
        sum+=f[dst[d]];
    }
    for(int d=0;d<6;++d) g[d]=m.s(8,8)*((1./6)/(f[dst[d]]/sum));
    std::cout<<std::setprecision(17)<<"threshold,side,c,minPred,maxPred,n,killed,survived,ordinary,split2,split3,scoreMismatch,costMismatch\n";
    constexpr int H=10000;
    for(double threshold:{0.05,0.1,4.,8.}) for(int side=-1;side<=1;++side){
        if(threshold==0.05 && side!=0) continue;
        Vec w=h;
        bool found=false;
        for(int k=0;k<1024 && !found;++k){
            w[src]=std::ldexp(1024.+k,-20);
            found=true;
            for(int d=0;d<6;++d){
                w[dst[d]]=tune(g[d],w[src],threshold,side);
                if(!(w[dst[d]]>0)) found=false;
            }
        }
        if(!found) return 3;
        int killed=0,survived=0,normal=0,two=0,three=0,scores=0,costs=0;
        double lo=INFINITY,hi=0;
        for(int k=0;k<H;++k){
            auto seed=2260000000ULL+k;
            Engine a(seed),b=a,c=a,probe=a;
            std::uniform_real_distribution<double> u(0,1);
            double pick=u(probe)*sum,cum=0;
            int d=0;
            for(;d<5;++d){ cum+=f[dst[d]]; if(pick<cum) break; }
            double y=pred(g[d],w[dst[d]],w[src]);
            lo=std::min(lo,y); hi=std::max(hi,y);
            auto B=runHistory(a,m,f,f,f[src],0.1,4,8,8,8);
            auto T=runHistory(b,m,f,w,w[src],0.1,4,8,8,8);
            auto test=resume(c,m,f,w);
            if(y<0.1){
                if(u(probe)>=y/0.1){
                    ++killed;
                    if(T.cost!=1 || T.score!=0) return 4;
                }else ++survived;
            }else if(y<=4) ++normal;
            else if(y<=8) ++two;
            else ++three;
            scores+=(B.score!=test.B.score)+(T.score!=test.T.score);
            costs+=(B.cost!=test.B.cost)+(T.cost!=test.T.cost);
            if(k==0 && T.score!=runMc(m,f,w,1,1,seed-101,0.1,4,8,8,8).mean) return 5;
        }
        std::cout<<threshold<<','<<side<<','<<w[src]<<','<<lo<<','<<hi<<','<<H<<','<<killed<<','
                 <<survived<<','<<normal<<','<<two<<','<<three<<','<<scores<<','<<costs<<'\n';
        if(scores || costs) return 6;
    }
}
