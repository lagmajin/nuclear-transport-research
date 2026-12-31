#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

using Vec=std::vector<double>;
static double norm(const Vec& v){
    double e=0;
    for(double x:v) e=std::max(e,std::abs(x));
    return e;
}

int main(){
    std::cout<<std::setprecision(12)<<"b,ref,hErr,maxRatio,tail,bound,mcVar,boundOverVar,z,setup_ms\n";
    for(double b:{0.113,0.15,0.237}) for(int ref:{0,1}){
        auto start=std::chrono::steady_clock::now();
        Model m;
        m.b=b;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 1;
        Vec f(m.size()),h(m.size()),r(m.size()),cost(m.size()),v(m.size()),next(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,h,r);
        residual(m,h,r);
        const double eps=norm(r)/0.1;
        const auto& W=ref?h:f;
        const auto src=nodeIndex(m,8,8,8);
        const double c=W[src];
        double ratio=0;
        struct Edge {long long dst; double p;};
        std::vector<std::vector<Edge>> rows(m.size());
        for(int z=1;z<=16;++z) for(int y=1;y<=16;++y) for(int x=1;x<=16;++x){
            auto i=nodeIndex(m,x,y,z);
            double p=m.s(x,y)/6;
            if(!(p>0 && m.s(x,y)<=0.9 && W[i]>0)) return 2;
            long long dst[6]{};
            double a[6],sum=0;
            for(int d=0;d<6;++d){
                int status=stepResolve(m,x,y,z,d,dst[d]);
                if(status==0) dst[d]=-1;
                else if(status==1) rows[i].push_back({dst[d],p});
                else return 3;
                a[d]=status?f.at(dst[d]):1;
                sum+=a[d];
            }
            for(double w:{0.1*c/W[i],4*c/W[i]}){
                double local=0;
                for(int d=0;d<6;++d){
                    double q=a[d]/sum;
                    if(!(q>=1e-12 && q<=1-1e-12)) return 4;
                    double g=p/q;
                    auto j=dst[d];
                    double center=std::abs(g*(j<0?1:h[j])-h[i])+(j<0?0:g*eps);
                    local+=w*q*center*center;
                    if(j>=0){
                        ratio=std::max(ratio,g*W[j]/W[i]);
                        double upper=h[j]+eps;
                        local+=p*std::max(0.,0.1*c/W[j]-w*g)*upper*upper;
                    }
                }
                cost[i]=std::max(cost[i],local);
            }
        }
        if(!(ratio<64)) return 5;
        for(int k=0;k<400;++k){
            next=cost;
            for(size_t i=0;i<v.size();++i)
                for(auto e:rows[i]) next[i]+=e.p*v[e.dst];
            v.swap(next);
        }
        double tail=norm(cost)*std::pow(0.9,400)/0.1;
        double bound=v[src]+tail;
        double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        auto mc=runMc(m,f,W,1,200000,206000000ULL+int(b*1000),0.1,4,8,8,8);
        double var=mc.sd*mc.sd,z=(mc.mean-h[src])*std::sqrt(200000.)/mc.sd;
        std::cout<<b<<','<<ref<<','<<eps<<','<<ratio<<','<<tail<<','<<bound<<','<<var<<','<<bound/var<<','<<z<<','<<ms<<'\n';
        if(!(std::abs(z)<=3 && bound>0 && std::isfinite(bound))) return 6;
    }
}
