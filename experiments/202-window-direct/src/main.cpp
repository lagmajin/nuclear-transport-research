#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

using Clock=std::chrono::steady_clock;
static double ms(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double,std::milli>(b-a).count();
}

int main() {
    constexpr int n=8;
    std::cout<<std::setprecision(12)<<"b,H0,p,seed,ref,H,setup,mc,total,mean,se,z,minF,minW,maxW\n";
    std::cerr<<"b,H0,B_ms,T_ms,diff,half95,se_ratio\n";
    for(double b:{0.113,0.237}) for(int h:{80000,600000}) {
        Model m;
        m.b=b;
        std::vector<double> truth(m.size()),res(m.size());
        for(int k=0;k<400;++k) jacobiStep(m,truth,res);
        double sum[2]={},v[2]={},sq=0;
        for(int p=0;p<n;++p) {
            const auto seed=202000000ULL+(b>0.2?1000000:0)+h+101*p;
            double t[2];
            for(int j=0;j<2;++j) {
                const int ref=(p+j)%2;
                const int H=ref?h*1104/1000:h;
                auto start=Clock::now();
                const auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
                std::vector<double> f(m.size()),r(m.size()),w;
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                if(ref) {
                    w.resize(m.size());
                    std::vector<double> rw(m.size());
                    for(int k=0;k<400;++k) jacobiStep(m,w,rw);
                }
                const auto& W=ref?w:f;
                auto ready=Clock::now();
                auto a=runMc(m,f,W,1,H,seed,0.1,4,8,8,8);
                auto end=Clock::now();
                t[ref]=ms(start,end);
                sum[ref]+=t[ref];
                double se=a.sd/std::sqrt(double(H));
                v[ref]+=se*se;
                double z=(a.mean-truth[nodeIndex(m,8,8,8)])/se;
                auto low=[](const auto& x){return *std::min_element(x.begin(),x.end());};
                if(!(low(f)>0 && low(W)>0 && std::isfinite(z))) return 2;
                std::cout<<b<<','<<h<<','<<p<<','<<seed+101<<','<<ref<<','<<H<<','
                         <<ms(start,ready)<<','<<ms(ready,end)<<','<<t[ref]<<','<<a.mean<<','
                         <<se<<','<<z<<','<<low(f)<<','<<low(W)<<','<<a.maxW<<'\n';
            }
            sq+=(t[1]-t[0])*(t[1]-t[0]);
        }
        double d=(sum[1]-sum[0])/n;
        std::cerr<<b<<','<<h<<','<<sum[0]/n<<','<<sum[1]/n<<','<<d<<','
                 <<2.364624*std::sqrt((sq-n*d*d)/(n*(n-1)))<<','<<std::sqrt(v[1]/v[0])<<'\n';
    }
}
