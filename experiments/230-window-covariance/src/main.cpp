#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>

struct Entry {
    long long seed=0;
    double B=0,T=0,D=0;
    double cov()const{return (B+T-D)/2;}
};
struct S {
    double mean=0,sq=0;
    int n=0;
    void add(double x){
        double d=x-mean;
        mean+=d/++n;
        sq+=d*(x-mean);
    }
    double half()const{return 2.200985*std::sqrt(sq/(n*(n-1)));}
};
int main(int argc,char** argv){
    if(argc!=2) return 1;
    std::ifstream in(argv[1]);
    std::string line;
    if(!std::getline(in,line) || line.find("b,p,seed,independent,setup,mc,varB,varT,varDiff,")!=0) return 2;
    std::map<double,std::array<std::array<Entry,2>,12>> data;
    while(std::getline(in,line)){
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        int p,ind;
        double b,setup,mc;
        Entry x;
        if(!(row>>b>>p>>x.seed>>ind>>setup>>mc>>x.B>>x.T>>x.D)) return 3;
        auto& target=data[b].at(p).at(ind);
        if(target.seed || !(x.B>0 && x.T>0 && x.D>0)) return 4;
        target=x;
    }
    if(data.size()!=3) return 5;
    std::cout<<std::setprecision(13)<<"b,p,seed,commonCov,indCov,halfDiff,covDiff,control\n";
    std::cerr<<std::setprecision(13)<<"b,indCov,indHalf,halfDiff,halfDiffHalf,covDiff,covDiffHalf,control,controlHalf,looMin,looMax\n";
    for(const auto& [b,group]:data){
        S ind,A,B,control;
        double lo=INFINITY,hi=-INFINITY;
        for(int p=0;p<12;++p){
            auto [x,y]=group[p];
            if(!x.seed || x.seed!=y.seed || x.B!=y.B) return 6;
            double a=(y.D-x.D)/2,c=x.cov()-y.cov(),d=(x.T-y.T)/2;
            if(std::abs(c-a-d)>1e-19) return 7;
            ind.add(y.cov()); A.add(a); B.add(c); control.add(d);
            lo=std::min(lo,c); hi=std::max(hi,c);
            std::cout<<b<<','<<p<<','<<x.seed<<','<<x.cov()<<','<<y.cov()<<','<<a<<','<<c<<','<<d<<'\n';
        }
        std::cerr<<b<<','<<ind.mean<<','<<ind.half()<<','<<A.mean<<','<<A.half()<<','
                 <<B.mean<<','<<B.half()<<','<<control.mean<<','<<control.half()<<','
                 <<(12*B.mean-hi)/11<<','<<(12*B.mean-lo)/11<<'\n';
    }
}
