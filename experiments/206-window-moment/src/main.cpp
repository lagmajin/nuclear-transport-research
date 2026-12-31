#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

int main(){
    std::cout<<std::setprecision(12)<<"b,ref,minQ,maxQ,sMax,maxFactor,maxRatio,minW,maxW,U,lower,varBound,mcVar,z\n";
    for(double b:{0.113,0.15,0.237}){
        Model m;
        m.b=b;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 1;
        std::vector<double> f(m.size()),r(m.size()),t(m.size()),rt(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,t,rt);
        for(int ref:{0,1}){
            const auto& W=ref?t:f;
            double minQ=1,maxQ=0,sMax=0,factor=0,ratio=0;
            auto bounds=std::minmax_element(W.begin(),W.end());
            if(!(*bounds.first>0 && std::isfinite(*bounds.second))) return 2;
            for(int z=1;z<=16;++z) for(int y=1;y<=16;++y) for(int x=1;x<=16;++x){
                double a[6],sum=0,s=m.s(x,y);
                long long dst[6]{};
                bool inside[6];
                sMax=std::max(sMax,s);
                for(int d=0;d<6;++d){
                    int status=stepResolve(m,x,y,z,d,dst[d]);
                    if(status!=0 && status!=1) return 3;
                    inside[d]=status==1;
                    a[d]=inside[d]?f.at(dst[d]):1;
                    sum+=a[d];
                }
                for(int d=0;d<6;++d){
                    double q=a[d]/sum;
                    if(!(q>=1e-12 && q<=1-1e-12)) return 4;
                    minQ=std::min(minQ,q);
                    maxQ=std::max(maxQ,q);
                    factor=std::max(factor,s/(6*q));
                    if(inside[d]) ratio=std::max(ratio,s/(6*q)*W[dst[d]]/W[nodeIndex(m,x,y,z)]);
                }
            }
            if(!(ratio<64 && sMax<1)) return 5;
            auto src=nodeIndex(m,8,8,8);
            double U=4*W[src]/ *bounds.first,L=0.1*W[src]/ *bounds.second;
            double bound=std::max(U*factor,U*0.025)*sMax/(1-sMax);
            auto mc=runMc(m,f,W,1,200000,206000000ULL+int(b*1000),0.1,4,8,8,8);
            double z=(mc.mean-t[src])*std::sqrt(200000.)/mc.sd;
            std::cout<<b<<','<<ref<<','<<minQ<<','<<maxQ<<','<<sMax<<','<<factor<<','<<ratio<<','
                     <<*bounds.first<<','<<*bounds.second<<','<<U<<','<<L<<','<<bound<<','<<mc.sd*mc.sd<<','<<z<<'\n';
            if(!(std::abs(z)<=3)) return 6;
        }
    }
}
