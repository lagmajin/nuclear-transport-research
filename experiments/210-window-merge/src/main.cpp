#include <sstream>
#define OUTWARD_LIBRARY
#include "../../208-window-outward/src/main.cpp"

struct Reach {
    double mass=0,lo=INFINITY,hi=0;
};
static void measure(double b,int ref,const std::vector<Row>& rows,const Vec& f,
                    const Vec& h,const Vec& W,double eps,int src,const Vec& v,
                    double err,double fixed){
    using Clock=std::chrono::steady_clock;
    auto start=Clock::now();
    std::vector<Reach> a(rows.size()),next(rows.size());
    a[src]={1,1,1};
    double score=0,best=fixed;
    int count=0,cross=0;
    std::ostringstream log;
    log<<std::setprecision(17);
    for(int depth=1;depth<=24;++depth){
        std::fill(next.begin(),next.end(),Reach{});
        for(size_t i=0;i<rows.size();++i){
            auto x=a[i];
            if(!x.mass) continue;
            ++count;
            I sum=0,p=I(rows[i].s)/6;
            for(int j:rows[i].dst) sum=sum+I(j<0?1:f[j]);
            double lowCost=0,highCost=0;
            for(int j:rows[i].dst){
                I q=I(j<0?1:f[j])/sum,g=p/q;
                I target=j<0?I(1):I(down(h[j]-eps),up(h[j]+eps));
                I dev=mag(g*target-I(h[i]));
                I dir=q*dev*dev;
                lowCost=up(lowCost+up(x.lo*dir.h));
                highCost=up(highCost+up(x.hi*dir.h));
                if(j<0) continue;
                I L=I(0.1)*W[src]/W[j],U=I(4)*W[src]/W[j];
                if(!((g*W[j]/W[i]).h<2)) std::abort();
                I rr=p*target*target;
                auto penalty=[&](double w){return (rr*std::max(0.,(L-I(w)*g).h)).h;};
                lowCost=up(lowCost+penalty(x.lo));
                highCost=up(highCost+penalty(x.hi));
                I raw=I(x.lo,x.hi)*g;
                I child{std::max(raw.l,L.l),std::max(raw.h,L.h)};
                if(raw.l>U.h) child=raw/2;
                else if(raw.h>U.l){
                    ++cross;
                    child={std::min(child.l,down(U.l/2)),U.h};
                }
                auto& y=next[j];
                y.lo=std::min(y.lo,child.l);
                y.hi=std::max(y.hi,child.h);
                y.mass=up(y.mass+up(x.mass*p.h));
            }
            score=up(score+up(x.mass*std::max(lowCost,highCost)));
        }
        a.swap(next);
        double bound=score;
        for(size_t i=0;i<a.size();++i)
            if(a[i].mass) bound=up(bound+up(a[i].mass*up(v[i]+err)));
        if(!(bound>0 && std::isfinite(bound))) std::abort();
        best=std::min(best,bound);
        double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        log<<b<<','<<ref<<','<<depth<<','<<count<<','<<cross<<','<<bound<<','<<best
           <<','<<100*(1-best/fixed)<<','<<ms<<'\n';
    }
    std::cerr<<log.str();
}
int main(){
    std::cerr<<"b,ref,depth,nodes,cross,raw,best,dropPct,extra_ms\n";
    return runOutward(measure);
}
