#define OUTWARD_LIBRARY
#include "../../208-window-outward/src/main.cpp"
#include <array>

// Inclusive indices. For a straddling image skip the open gap (a,b).
struct Span { int lo,hi,a,b; };
struct Cell {
    double local=0;
    std::array<Span,6> spans{};
    int n=0;
};

template<bool deep,bool lower=false>
static void measure(double b,int ref,const std::vector<Row>& rows,const Vec& f,
                    const Vec& h,const Vec& W,double eps,int src,const Vec& v,
                    double err,double fixed){
    using Clock=std::chrono::steady_clock;
    const std::array<int,3> grid=deep?std::array<int,3>{64,128,256}:std::array<int,3>{16,32,64};
    for(int bins:grid){
        auto start=Clock::now();
        const int N=int(rows.size())*bins;
        auto cell=[&](int i,double y){
            return i*bins+std::clamp(int(y*(bins/4)),0,bins-1);
        };
        std::vector<Cell> map(N+1);
        Vec init(N+1);
        long long crosses=0,gaps=0;
        for(int k=0;k<=N;++k){
            int i=k==N?src:k/bins;
            if(k!=N && 4.*(k%bins+1)/bins<0.1) continue;
            I y=k==N?I(1):I(std::max(0.1,4.*(k%bins)/bins),4.*(k%bins+1)/bins);
            I w=y*W[src]/W[i];
            const Row& row=rows[i];
            I sum=0,p=I(row.s)/6;
            for(int j:row.dst) sum=sum+I(j<0?1:f[j]);
            auto& c=map[k];
            double low=0,high=0,floorCost=0;
            for(int j:row.dst){
                I q=I(j<0?1:f[j])/sum,g=p/q;
                I t=j<0?I(1):I(down(h[j]-eps),up(h[j]+eps));
                I dev=mag(g*t-I(h[i]));
                I dir=q*dev*dev;
                if constexpr(lower){
                    I diff=g*t-I(down(h[i]-eps),up(h[i]+eps));
                    I dist=std::max({0.,diff.l,-diff.h});
                    floorCost=std::max(0.,down(floorCost+(w*q*dist*dist).l));
                }
                low=up(low+up(w.l*dir.h));
                high=up(high+up(w.h*dir.h));
                if(j<0) continue;
                I L=I(0.1)*W[src]/W[j],rr=p*t*t;
                if constexpr(lower){
                    I gap=std::max(0.,(L-w*g).l);
                    floorCost=std::max(0.,down(floorCost+(rr*gap).l));
                }
                auto penalty=[&](double z){return (rr*std::max(0.,(L-I(z)*g).h)).h;};
                low=up(low+penalty(w.l));
                high=up(high+penalty(w.h));
                I raw=y*g*W[j]/W[i];
                if(!(raw.h<8)) std::abort();
                Span& s=c.spans[c.n++];
                if(raw.l>4){
                    s.lo=cell(j,raw.l/2); s.hi=cell(j,raw.h/2);
                }else if(raw.h<=4){
                    s.lo=cell(j,std::max(0.1,raw.l)); s.hi=cell(j,std::max(0.1,raw.h));
                }else{
                    ++crosses;
                    s.lo=cell(j,std::min(2.,raw.l)); s.hi=cell(j,4);
                    s.a=cell(j,raw.h/2); s.b=cell(j,raw.l);
                    gaps+=s.a+1<s.b;
                }
            }
            c.local=lower?floorCost:std::max(low,high);
            init[k]=lower?0:(k==N?fixed:up(v[i]+err));
        }
        auto ms=[](auto t){return std::chrono::duration<double,std::milli>(Clock::now()-t).count();};
        double setup=ms(start);
        for(int split=deep?1:0;split<=1;++split){
            start=Clock::now();
            Vec cost=init,next(N+1);
            long long used=0;
            for(int depth=1;depth<=(deep?96:24);++depth){
                for(int k=0;k<=N;++k){
                    const auto& c=map[k];
                    double acc=c.local;
                    double p=rows[k==N?src:k/bins].s/6;
                    p=lower?down(p):up(p);
                    for(int d=0;d<c.n;++d){
                        const Span& s=c.spans[d];
                        double best=lower?INFINITY:0;
                        for(int j=s.lo;j<=s.hi;++j){
                            if(split && j>s.a && j<s.b) continue;
                            best=lower?std::min(best,cost[j]):std::max(best,cost[j]);
                        }
                        if(split && s.a+1<s.b){
                            for(int j=s.a+1;j<s.b;++j)
                                if(lower?cost[j]<best:cost[j]>best){ ++used; break; }
                        }
                        if(!std::isfinite(best)) std::abort();
                        acc=lower?std::max(0.,down(acc+down(p*best))):up(acc+up(p*best));
                    }
                    next[k]=lower?std::max(cost[k],acc):std::min(cost[k],acc);
                }
                cost.swap(next);
                if(depth==6 || depth==12 || depth==24 || depth==48 || depth==96)
                    std::cerr<<b<<','<<ref<<','<<bins<<','<<split<<','<<depth<<','<<crosses<<','
                             <<gaps<<','<<used<<','<<cost[N]<<','<<100*(1-cost[N]/fixed)<<','
                             <<setup<<','<<ms(start)<<'\n';
            }
        }
    }
}
#ifndef SIDES_LIBRARY
int main(){
    std::cerr<<std::setprecision(17)<<"b,ref,bins,split,depth,crosses,gaps,used,bound,dropPct,setup_ms,solve_ms\n";
    return runOutward(measure<false>);
}
#endif
