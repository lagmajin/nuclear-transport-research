#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

int main(){
    std::cout<<std::setprecision(12)<<"b,k,minF,minW,edges,nonpos,clips,minQ,maxQ,maxNormErr,maxWeightErr,zB,zT\n";
    int bad=0;
    for(double b:{0.113,0.15,0.237}){
        Model m;
        m.b=b;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 1;
        std::vector<double> f(m.size()),w(m.size()),r(m.size()),rw(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,w,rw);
        double mf=*std::min_element(f.begin(),f.end()),mw=*std::min_element(w.begin(),w.end());
        if(!(mf>0 && mw>0)) return 2;
        int edges=0,nonpos=0,clips=0;
        double lo=1,hi=0,norm=0,err=0;
        for(int z=1;z<=m.gz;++z) for(int y=1;y<=m.gy;++y) for(int x=1;x<=m.gx;++x){
            double a[6],sum=0,total=0;
            for(int d=0;d<6;++d){
                long long dst=0;
                int status=stepResolve(m,x,y,z,d,dst);
                if(status!=0 && status!=1) return 3;
                a[d]=status?f.at(dst):1;
                sum+=a[d];
            }
            for(double v:a){
                double q=v/sum;
                if(!std::isfinite(q)) return 4;
                ++edges;
                nonpos+=q<=0;
                lo=std::min(lo,q);
                hi=std::max(hi,q);
                total+=q;
                double used=std::clamp(q,1e-12,1-1e-12);
                clips+=used!=q;
                err=std::max(err,std::abs(q*(m.s(x,y)*(1.0/6)/used)-m.s(x,y)/6));
            }
            norm=std::max(norm,std::abs(total-1));
        }
        std::cout<<b<<','<<cs.mCert<<','<<mf<<','<<mw<<','<<edges<<','<<nonpos<<','<<clips
                 <<','<<lo<<','<<hi<<','<<norm<<','<<err;
        bad|=nonpos || clips || norm>1e-14 || err>1e-14;
        for(int ref:{0,1}){
            auto a=runMc(m,f,ref?w:f,1,200000,204000000ULL+int(1000*b),0.1,4,8,8,8);
            double z=(a.mean-w[nodeIndex(m,8,8,8)])*std::sqrt(200000.)/a.sd;
            std::cout<<','<<z;
            bad|=!(std::abs(z)<=3);
        }
        std::cout<<'\n';
    }
    return bad;
}
