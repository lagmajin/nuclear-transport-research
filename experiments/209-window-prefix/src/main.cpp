#define OUTWARD_LIBRARY
#include "../../208-window-outward/src/main.cpp"

static void measure(double b,int ref,const std::vector<Row>& rows,const Vec& f,
                    const Vec& h,const Vec& W,double eps,int src,const Vec& v,
                    double err,double fixed){
    for(int depth=1;depth<=6;++depth){
        int nodes=0,fallback=0;
        auto start=std::chrono::steady_clock::now();
        auto visit=[&](auto&& self,int i,I w,int left)->double{
            const double tail=up(v[i]+err);
            if(!left) return tail;
            ++nodes;
            const Row& row=rows[i];
            I sum=0,p=I(row.s)/6;
            for(int j:row.dst) sum=sum+I(j<0?1:f[j]);
            double total=0;
            for(int j:row.dst){
                I q=I(j<0?1:f[j])/sum,g=p/q;
                I target=j<0?I(1):I(down(h[j]-eps),up(h[j]+eps));
                I dev=mag(g*target-I(h[i]));
                total=up(total+(w*q*dev*dev).h);
                if(j<0) continue;
                I raw=w*g,low=I(0.1)*W[src]/W[j];
                total=up(total+(p*std::max(0.,(low-raw).h)*target*target).h);
                I child{std::max(raw.l,low.l),std::max(raw.h,low.h)};
                I scale=raw*W[j]/W[src]/4;
                if(scale.l>1 && scale.h<=2) child=raw/2;
                else if(scale.h>1){
                    // Ambiguous split count: use the state-only continuation.
                    if(left>1) ++fallback;
                    total=up(total+(p*up(v[j]+err)).h);
                    continue;
                }
                total=up(total+(p*self(self,j,child,left-1)).h);
            }
            return std::min(total,tail);
        };
        double result=visit(visit,src,1,depth);
        double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        if(!(result>0 && std::isfinite(result))) std::abort();
        std::cerr<<b<<','<<ref<<','<<depth<<','<<nodes<<','<<fallback<<','<<fixed<<','
                 <<result<<','<<100*(1-result/fixed)<<','<<ms<<'\n';
    }
}

int main(){
    std::cerr<<std::setprecision(17)<<"b,ref,depth,nodes,fallback,fixed,bound,dropPct,extra_ms\n";
    return runOutward(measure);
}
