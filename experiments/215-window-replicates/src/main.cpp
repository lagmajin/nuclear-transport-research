#define WINDOW_KERNEL_ONLY
#include "../../200-wintref-baseb/src/main.cpp"
#include <fstream>
#include <sstream>

int main(int argc,char** argv){
    if(argc!=2) return 1;
    std::ifstream data(argv[1]);
    std::string line;
    if(!std::getline(data,line) || line.find("b,ref,bins,split,depth,crosses,gaps,used,bound,")!=0) return 2;
    std::cout<<std::setprecision(16)<<"b,ref,seed,mean,variance,z,maxW,bound,above,ms\n";
    std::cerr<<std::setprecision(12)<<"b,ref,avgVar,half95,bound,boundRatio,above,maxAbsZ,pooledZ,ms\n";
    constexpr int H=200000,n=24;
    int cases=0;
    while(std::getline(data,line)){
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream in(line);
        double b,bound;
        int ref,bins,split,depth,cross,gaps,used;
        if(!(in>>b>>ref>>bins>>split>>depth>>cross>>gaps>>used>>bound)) return 3;
        if(bins!=256 || depth!=96 || split!=1) continue;
        ++cases;
        Model m;
        m.b=b;
        auto cs=certScan(m,0.95);
        if(cs.mCert<0) return 4;
        std::vector<double> f(m.size()),h(m.size()),r(m.size());
        for(int k=0;k<cs.mCert;++k) jacobiStep(m,f,r);
        for(int k=0;k<400;++k) jacobiStep(m,h,r);
        double mean=0,sq=0,est=0,maxZ=0,total=0;
        int above=0;
        for(int p=0;p<n;++p){
            auto seed=215000000ULL+100000*int(std::round(b*1000))+101*p;
            auto start=std::chrono::steady_clock::now();
            auto mc=runMc(m,f,ref?h:f,1,H,seed,0.1,4,8,8,8);
            double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
            double var=mc.sd*mc.sd,z=(mc.mean-h[nodeIndex(m,8,8,8)])*std::sqrt(double(H))/mc.sd;
            if(!(var>0 && std::isfinite(z))) return 5;
            maxZ=std::max(maxZ,std::abs(z));
            double d=var-mean;
            mean+=d/(p+1);
            sq+=d*(var-mean);
            est+=mc.mean;
            total+=ms;
            above+=var>bound;
            std::cout<<b<<','<<ref<<','<<seed+101<<','<<mc.mean<<','<<var<<','<<z<<','
                     <<mc.maxW<<','<<bound<<','<<(var>bound)<<','<<ms<<'\n';
        }
        double z=(est/n-h[nodeIndex(m,8,8,8)])*std::sqrt(n*H/mean);
        std::cerr<<b<<','<<ref<<','<<mean<<','<<2.068658*std::sqrt(sq/(n*(n-1)))<<','
                 <<bound<<','<<bound/mean<<','<<above<<','<<maxZ<<','<<z<<','<<total/n<<'\n';
    }
    return cases==6?0:6;
}
