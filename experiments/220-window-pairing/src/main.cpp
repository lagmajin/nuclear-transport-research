#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <vector>

using Vec=std::vector<double>;
struct Metrics {double corr,ratio;};
static Metrics metrics(const Vec& a,const Vec& b,int skip=-1){
    double x=0,y=0,xx=0,yy=0,xy=0;
    int n=0;
    for(int i=0;i<int(a.size());++i) if(i!=skip){
        double dx=a[i]-x,dy=b[i]-y;
        ++n;
        x+=dx/n; y+=dy/n;
        xx+=dx*(a[i]-x); yy+=dy*(b[i]-y); xy+=dx*(b[i]-y);
    }
    return {xy/std::sqrt(xx*yy),1-2*xy/(xx+yy)};
}
int main(int argc,char** argv){
    if(argc!=3) return 1;
    std::mt19937_64 rng(220000000);
    std::cout<<std::setprecision(12)<<"exp,b,n,corr,pairedVarRatio,looMin,looMax,omitSecond,permP,permSE\n";
    for(int file=1;file<=2;++file){
        std::map<std::string,std::map<int,std::array<double,2>>> data;
        std::ifstream in(argv[file]);
        std::string line;
        if(!std::getline(in,line) || line.find(file==1?"b,ref,seed,mean,":"block,b,seed,ref,H,setup,mc,total,mean,")!=0) return 2;
        while(std::getline(in,line)){
            std::istringstream row(line);
            std::vector<std::string> r;
            for(std::string s;std::getline(row,s,',');) r.push_back(s);
            if(r.size()!=(file==1?10u:14u)) return 3;
            double& x=data[r[file-1]][std::stoi(r[2])].at(std::stoi(r[file==1?1:3]));
            if(x!=0) return 4;
            x=std::stod(r[file==1?3:8]);
        }
        if(data.size()!=(file==1?3u:2u)) return 5;
        for(const auto& [b,pairs]:data){
            Vec a,t;
            for(const auto& [seed,p]:pairs){
                if(!(p[0]>0 && p[1]>0)) return 6;
                a.push_back(p[0]); t.push_back(p[1]);
            }
            if(a.size()!=(file==1?24u:12u)) return 7;
            auto observed=metrics(a,t);
            double lo=1,hi=-1;
            for(int i=0;i<int(a.size());++i){
                double c=metrics(a,t,i).corr;
                lo=std::min(lo,c); hi=std::max(hi,c);
            }
            double second=metrics(a,t,1).corr;
            constexpr int N=99999;
            int count=0;
            for(int k=0;k<N;++k){
                std::shuffle(t.begin(),t.end(),rng);
                count+=std::abs(metrics(a,t).corr)>=std::abs(observed.corr)-1e-12;
            }
            double p=(count+1.)/(N+1.);
            std::cout<<(file==1?215:218)<<','<<b<<','<<a.size()<<','<<observed.corr<<','<<observed.ratio
                     <<','<<lo<<','<<hi<<','<<second<<','<<p<<','<<std::sqrt(p*(1-p)/N)<<'\n';
        }
    }
}
