#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"
#include <cfenv>
#include <limits>

static_assert(std::numeric_limits<double>::is_iec559);
using Vec=std::vector<double>;
struct I {
    double l,h;
    I(double x):l(x),h(x){}
    I(double a,double b):l(a),h(b){}
};
static double up(double x){return std::nextafter(x,INFINITY);}
static double down(double x){return std::nextafter(x,-INFINITY);}
static I operator+(I x,I y){return {down(x.l+y.l),up(x.h+y.h)};}
static I operator-(I x,I y){return {down(x.l-y.h),up(x.h-y.l)};}
// Products and quotients below only take nonnegative operands.
static I operator*(I x,I y){
    if(!(x.l>=0 && y.l>=0)) std::abort();
    return {std::max(0.,down(x.l*y.l)),up(x.h*y.h)};
}
static I operator/(I x,I y){
    if(!(x.l>=0 && y.l>0)) std::abort();
    return {std::max(0.,down(x.l/y.h)),up(x.h/y.l)};
}
static double mag(I x){return std::max(std::abs(x.l),std::abs(x.h));}
struct Row {int dst[6]; double s;};
template<class Inspect>
static int runOutward(Inspect inspect){
    if(std::fegetround()!=FE_TONEAREST || down(1.)>=1. || up(1.)<=1.) return 1;
    std::cout<<std::setprecision(17)<<"b,ref,hError,maxRatio,vError,uniformStart,fixedStart,dropPct,mcVar,z\n";
    for(double b:{0.113,0.15,0.237}){
        Model m;
        m.b=b;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 2;
        Vec f(m.size()),h(m.size()),r(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,h,r);
        const int src=int(nodeIndex(m,8,8,8));
        std::vector<Row> rows(m.size());
        double eps=0;
        for(int z=1;z<=16;++z) for(int y=1;y<=16;++y) for(int x=1;x<=16;++x){
            auto i=nodeIndex(m,x,y,z);
            Row& row=rows[i];
            row.s=m.s(x,y);
            if(!(row.s>0 && row.s<0.901 && h[i]>0 && f[i]>0)) return 3;
            I sum=0;
            for(int d=0;d<6;++d){
                long long dst=0;
                int status=stepResolve(m,x,y,z,d,dst);
                if(status!=0 && status!=1) return 4;
                row.dst[d]=status?int(dst):-1;
                sum=sum+I(status?h.at(dst):1);
            }
            eps=std::max(eps,mag(I(h[i])-I(row.s)/6*sum));
        }
        eps=up(11*eps); // 1/(1-S) < 11
        for(int ref:{0,1}){
            const auto& W=ref?h:f;
            Vec cost(m.size()),v(m.size()),next(m.size());
            double first=0,ratio=0;
            for(int i=0;i<m.size();++i){
                const Row& row=rows[i];
                I p=I(row.s)/6,sum=0;
                for(int j:row.dst) sum=sum+I(j<0?1:f[j]);
                auto local=[&](I w){
                    I val=0;
                    for(int j:row.dst){
                        I q=I(j<0?1:f[j])/sum;
                        if(!(q.l>1e-12 && q.h<1-1e-12)) std::abort();
                        I g=p/q;
                        I target=j<0?I(1):I(down(h[j]-eps),up(h[j]+eps));
                        I dev=mag(g*target-I(h[i]));
                        val=val+w*q*dev*dev;
                        if(j>=0){
                            ratio=std::max(ratio,(g*W[j]/W[i]).h);
                            I gap=I(0.1)*W[src]/W[j]-w*g;
                            val=val+p*std::max(0.,gap.h)*target*target;
                        }
                    }
                    return val.h;
                };
                cost[i]=std::max(local(I(0.1)*W[src]/W[i]),local(I(4)*W[src]/W[i]));
                if(i==src) first=local(1);
            }
            if(!(ratio<64)) return 5;
            for(int k=0;k<400;++k){
                for(size_t i=0;i<v.size();++i){
                    double s=0;
                    for(int j:rows[i].dst) if(j>=0) s+=v[j];
                    next[i]=cost[i]+rows[i].s/6*s;
                }
                v.swap(next);
            }
            double err=0;
            auto apply=[&](int i){
                I t=0;
                for(int j:rows[i].dst) if(j>=0) t=t+I(v[j]);
                return I(rows[i].s)/6*t;
            };
            for(int i=0;i<m.size();++i)
                err=std::max(err,mag(I(cost[i])+apply(i)-I(v[i])));
            err=up(11*err);
            double all=up(v[src]+err),fixed=(I(first)+apply(src)+I(err)).h;
            if(!(std::isfinite(all) && fixed>0 && fixed<=all)) return 6;
            inspect(b,ref,rows,f,h,W,eps,src,v,err,fixed);
            auto mc=runMc(m,f,W,1,200000,206000000ULL+int(1000*b),0.1,4,8,8,8);
            double z=(mc.mean-h[src])*std::sqrt(200000.)/mc.sd;
            std::cout<<b<<','<<ref<<','<<eps<<','<<ratio<<','<<err<<','<<all<<','<<fixed
                     <<','<<100*(1-fixed/all)<<','<<mc.sd*mc.sd<<','<<z<<'\n';
            if(!(std::abs(z)<=3)) return 7;
        }
    }
    return 0;
}

#ifndef OUTWARD_LIBRARY
int main(){
    return runOutward([](const auto&...){});
}
#endif
