#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

int main(){
    // Exp216, 256 bins, depth 96. Freeze budgets independently of the timing sample.
    constexpr int budget[2][2]={{572273,650217},{402460,454255}};
    using Clock=std::chrono::steady_clock;
    using Ms=std::chrono::duration<double,std::milli>;
    constexpr int n=12;
    double sum[2][2]{},sq[2]{},variance[2][2]{};
    std::cout<<std::setprecision(14)<<"block,b,seed,ref,H,setup,mc,total,mean,se,z,minF,minW,maxW\n";
    for(int k=0;k<n;++k) for(int j=0;j<2;++j){
        int i=(k+j)%2;
        Model m;
        m.b=i?0.237:0.113;
        auto seed=218000000ULL+10000*i+101*k;
        std::vector<double> h(m.size()),res(m.size());
        for(int s=0;s<400;++s) jacobiStep(m,h,res);
        double t[2];
        for(int l=0;l<2;++l){
            int ref=(k/2+i+l)%2,H=budget[i][ref];
            auto start=Clock::now();
            auto cs=certScan(m,0.95);
            if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) return 1;
            std::vector<double> f(m.size()),r(m.size()),w;
            for(int s=0;s<cs.mCert;++s) jacobiStep(m,f,r);
            if(ref){
                w.resize(m.size());
                std::vector<double> rw(m.size());
                for(int s=0;s<400;++s) jacobiStep(m,w,rw);
            }
            const auto& W=ref?w:f;
            auto ready=Clock::now();
            auto a=runMc(m,f,W,1,H,seed,0.1,4,8,8,8);
            auto end=Clock::now();
            t[ref]=Ms(end-start).count();
            double se=a.sd/std::sqrt(double(H)),z=(a.mean-h[nodeIndex(m,8,8,8)])/se;
            auto low=[](const auto& x){return *std::min_element(x.begin(),x.end());};
            if(!(low(f)>0 && low(W)>0 && std::isfinite(z))) return 2;
            sum[i][ref]+=t[ref];
            variance[i][ref]+=se*se;
            std::cout<<k<<','<<m.b<<','<<seed+101<<','<<ref<<','<<H<<','<<Ms(ready-start).count()
                     <<','<<Ms(end-ready).count()<<','<<t[ref]<<','<<a.mean<<','<<se<<','<<z<<','
                     <<low(f)<<','<<low(W)<<','<<a.maxW<<'\n';
        }
        sq[i]+=(t[1]-t[0])*(t[1]-t[0]);
    }
    std::cerr<<std::setprecision(12)<<"b,B,T,diff,half95,rmsB,rmsT\n";
    for(int i=0;i<2;++i){
        double d=(sum[i][1]-sum[i][0])/n;
        std::cerr<<(i?0.237:0.113)<<','<<sum[i][0]/n<<','<<sum[i][1]/n<<','<<d<<','
                 <<2.200985*std::sqrt((sq[i]-n*d*d)/(n*(n-1)))<<','
                 <<std::sqrt(variance[i][0]/n)<<','<<std::sqrt(variance[i][1]/n)<<'\n';
    }
}
