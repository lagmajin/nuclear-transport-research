#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"

using Clock = std::chrono::steady_clock;
static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}

int main() {
    constexpr int H=200000, n=8;
    std::cout << std::setprecision(12)
              << "b,p,seed,ref,setup,extra,mc,mean,sd,cost,maxW,minF,minW,z,total\n";
    for(int i=0;i<2;++i) {
        Model m;
        m.b=i?0.237:0.113;
        double sum=0,sq=0,setupDiff=0,slope=0,baseVar=0;
        for(int p=0;p<n;++p) {
            const auto seed=201000000ULL+i*100000+p*101;
            double total[2],rate[2];
            for(int j=0;j<2;++j) {
                const int ref=(p+j)%2;
                auto start=Clock::now();
                auto cs=certScan(m,0.95);
                if(cs.mCert<0 || cs.rhoLow<=0.90 || cs.mCert<1.25*cs.mPos) {
                    std::cerr<<"inactive "<<m.b<<" "<<cs.status<<" "<<cs.rhoLow<<'\n';
                    return 1;
                }
                std::vector<double> f(m.size()),r(m.size()),w;
                for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
                double setup=elapsed(start);
                start=Clock::now();
                if(ref) {
                    w.resize(m.size());
                    std::vector<double> rw(m.size());
                    for(int k=0;k<400;++k) jacobiStep(m,w,rw);
                }
                double extra=ref?elapsed(start):0;
                setupDiff+=(ref?1:-1)*(setup+extra);
                const auto& W=ref?w:f;
                double mf=*std::min_element(f.begin(),f.end()),mw=*std::min_element(W.begin(),W.end());
                if(!(mf>0 && mw>0)) return 2;
                start=Clock::now();
                auto a=runMc(m,f,W,1,H,seed,0.1,4,8,8,8);
                double mc=elapsed(start);
                rate[ref]=mc/H*a.sd*a.sd;
                total[ref]=setup+extra+mc/H*std::ceil(a.sd*a.sd*1e12);
                if(!ref) {
                    baseVar+=a.sd*a.sd;
                    w.resize(m.size());
                    std::vector<double> rw(m.size());
                    for(int k=0;k<400;++k) jacobiStep(m,w,rw);
                }
                double z=(a.mean-w[nodeIndex(m,8,8,8)])*std::sqrt(double(H))/a.sd;
                std::cout<<m.b<<','<<p<<','<<seed+101<<','<<ref<<','<<setup<<','<<extra<<','<<mc
                         <<','<<a.mean<<','<<a.sd<<','<<a.cost<<','<<a.maxW<<','<<mf<<','<<mw<<','<<z<<','<<total[ref]<<'\n';
            }
            double d=total[1]-total[0];
            sum+=d; sq+=d*d;
            slope+=rate[0]-rate[1];
        }
        std::cerr<<m.b<<" diff="<<sum/n<<" half95="<<2.364624*std::sqrt((sq-sum*sum/n)/(n*(n-1)))
                 <<" Hbreak="<<(slope>0?setupDiff/slope*baseVar/n:-1)<<'\n';
    }
}
