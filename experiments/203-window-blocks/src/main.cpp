#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

using Clock=std::chrono::steady_clock;
int main(){
    constexpr int n=12;
    double diff[2][n]{},sum[2][2]{},var[2][2]{};
    std::cout<<std::setprecision(12)<<"block,b,seed,ref,H,setup,mc,total,mean,se,z,minF,minW,maxW\n";
    for(int p=0;p<n;++p) for(int j=0;j<2;++j){
        int i=(p+j)%2;
        Model m;
        m.b=i?0.237:0.113;
        auto seed=203000000ULL+10000*i+101*p;
        std::vector<double> truth(m.size()),res(m.size());
        for(int k=0;k<400;++k) jacobiStep(m,truth,res);
        for(int l=0;l<2;++l){
            int ref=(p/2+i+l)%2,H=ref?662400:600000;
            auto start=Clock::now();
            auto cs=certScan(m,0.95);
            if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
            std::vector<double> f(m.size()),r(m.size()),w;
            for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
            if(ref){
                w.resize(m.size());
                std::vector<double> rw(m.size());
                for(int k=0;k<400;++k) jacobiStep(m,w,rw);
            }
            const auto& W=ref?w:f;
            auto ready=Clock::now();
            auto a=runMc(m,f,W,1,H,seed,0.1,4,8,8,8);
            auto end=Clock::now();
            using Ms=std::chrono::duration<double,std::milli>;
            double t=Ms(end-start).count(),se=a.sd/std::sqrt(double(H));
            double z=(a.mean-truth[nodeIndex(m,8,8,8)])/se;
            auto low=[](const auto& x){return *std::min_element(x.begin(),x.end());};
            if(!(low(f)>0 && low(W)>0 && std::isfinite(z))) return 2;
            diff[i][p]+=ref?t:-t;
            sum[i][ref]+=t;
            var[i][ref]+=se*se;
            std::cout<<p<<','<<m.b<<','<<seed+101<<','<<ref<<','<<H<<','<<Ms(ready-start).count()
                     <<','<<Ms(end-ready).count()<<','<<t<<','<<a.mean<<','<<se<<','<<z<<','
                     <<low(f)<<','<<low(W)<<','<<a.maxW<<'\n';
        }
    }
    std::cerr<<"b,B,T,diff,half95,looMin,looMax,Bfirst,Tfirst,seRatio\n";
    for(int i=0;i<2;++i){
        double d=(sum[i][1]-sum[i][0])/n,sq=0,lo=1e30,hi=-1e30,order[2]{};
        for(int p=0;p<n;++p){
            double x=diff[i][p],loo=(n*d-x)/(n-1);
            lo=std::min(lo,loo);
            hi=std::max(hi,loo);
            sq+=(x-d)*(x-d);
            order[(p/2+i)%2]+=x;
        }
        std::cerr<<(i?0.237:0.113)<<','<<sum[i][0]/n<<','<<sum[i][1]/n<<','<<d<<','
                 <<2.200985*std::sqrt(sq/(n*(n-1)))<<','<<lo<<','<<hi<<','<<order[0]/6
                 <<','<<order[1]/6<<','<<std::sqrt(var[i][1]/var[i][0])<<'\n';
    }
}
