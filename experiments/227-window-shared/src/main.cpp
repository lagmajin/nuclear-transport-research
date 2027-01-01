#define FOLD_LIBRARY
#include "../../213-window-symmetry/src/main.cpp"
#include <fstream>
#include <map>

static std::map<double,std::array<double,2>> upper;
struct Common {
    double local=0,p=0;
    std::array<std::pair<int,int>,6> span{};
    int count=0;
};

template<bool high,class Emit>
static void shared(Emit emit,double b,int ref,const std::vector<Row>& rows,const Vec& f,
                   const Vec& h,const Vec& W,double eps,int src,const Vec& v,double err,double){
    if(!symmetric(rows,f,h,W,v)) std::abort();
    if(!ref) return;
    for(int bins:{64,256,512}){
        auto start=std::chrono::steady_clock::now();
        const int N=256*bins;
        auto index=[&](int j,double y){return j*bins+std::min(bins-1,int(y*(bins/4)));};
        std::vector<Common> cells(N+1);
        Vec a(N+1),next(N+1);
        for(int k=0;k<=N;++k){
            if(k<N && 4.*(k%bins+1)/bins<0.1) continue;
            int i=k==N?project(src):k/bins;
            I y=k==N?I(1):I(std::max(0.1,4.*(k%bins)/bins),4.*(k%bins+1)/bins);
            I w=y*f[src]/f[i],sum=0,p=I(rows[i].s)/6;
            for(int j:rows[i].dst) sum=sum+I(j<0?1:f[j]);
            Common& c=cells[k];
            c.p=high?p.h:p.l;
            if(high) a[k]=up(v[i]+err);
            for(int raw:rows[i].dst){
                int j=project(raw);
                I q=I(j<0?1:f[j])/sum,g=p/q;
                I target=j<0?I(1):I(down(h[j]-eps),up(h[j]+eps));
                I e=g*target-I(down(h[i]-eps),up(h[i]+eps));
                I dist=high?mag(e):std::max({0.,e.l,-e.h});
                I term=w*q*dist*dist;
                c.local=high?up(c.local+term.h):std::max(0.,down(c.local+term.l));
                if(j<0) continue;
                I B=w*g*f[j]/f[src],T=w*g*h[j]/h[src];
                if(high && B.h>=0.1 && B.l<=4 && T.h>=0.1 && T.l<=4)
                    c.span[c.count++]={index(j,std::max(0.1,B.l)),index(j,std::min(4.,B.h))};
                else if(!high && B.l>=0.1 && B.h<=4 && T.l>=0.1 && T.h<=4)
                    c.span[c.count++]={index(j,B.l),index(j,B.h)};
            }
        }
        for(int depth=1;depth<=96;++depth){
            for(int k=0;k<=N;++k){
                auto& c=cells[k];
                double val=c.local;
                for(int d=0;d<c.count;++d){
                    auto [l,r]=c.span[d];
                    if(high){
                        double m=*std::max_element(a.begin()+l,a.begin()+r+1);
                        val=up(val+up(c.p*m));
                    }else{
                        double m=*std::min_element(a.begin()+l,a.begin()+r+1);
                        val=std::max(0.,down(val+down(c.p*m)));
                    }
                }
                next[k]=high?std::min(val,a[k]):std::max(val,a[k]);
            }
            a.swap(next);
            if(depth==12 || depth==24 || depth==48 || depth==96){
                double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
                emit(b,bins,depth,a[N],ms);
            }
        }
    }
}

#ifndef SHARED_LIBRARY
int main(int argc,char** argv){
    if(argc!=2) return 1;
    std::ifstream in(argv[1]);
    std::string line;
    if(!std::getline(in,line) || line.find("b,ref,bins,split,depth,crosses,gaps,used,bound,")!=0) return 2;
    while(std::getline(in,line)){
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream s(line);
        double b,val;
        int ref,bins,split,depth,cross,gaps,used;
        if(!(s>>b>>ref>>bins>>split>>depth>>cross>>gaps>>used>>val)) return 3;
        if(bins==256 && split && depth==96) upper[b].at(ref)=val;
    }
    std::cerr<<std::setprecision(17)<<"b,bins,depth,commonLower,naiveUpper,diffUpper,dropPct,ms\n";
    auto emit=[](double b,int bins,int depth,double x,double ms){
        auto U=upper.at(b);
        double naive=(I(2)*(I(U[0])+U[1])).h;
        double bound=(I(naive)-I(4)*x).h;
        if(!(x>0 && x<std::min(U[0],U[1]) && bound>0)) std::abort();
        std::cerr<<b<<','<<bins<<','<<depth<<','<<x<<','<<naive<<','<<bound<<','
                 <<100*(1-bound/naive)<<','<<ms<<'\n';
    };
    return runOutward([&](const auto&... args){shared<false>(emit,args...);});
}
#endif
