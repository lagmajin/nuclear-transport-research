#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

using Row=std::vector<std::string>;
static std::vector<Row> read(const char* path,const std::string& header){
    std::ifstream in(path);
    std::string line;
    std::vector<Row> rows;
    const auto columns=1+static_cast<std::size_t>(std::count(header.begin(),header.end(),','));
    bool first=true;
    while(std::getline(in,line)){
        line.erase(std::remove(line.begin(),line.end(),'"'),line.end());
        if(!line.empty() && line.back()=='\r') line.pop_back();
        if(first){
            if(line!=header) throw std::runtime_error("header");
            first=false;
            continue;
        }
        std::istringstream stream(line);
        Row row;
        for(std::string field;std::getline(stream,field,',');) row.push_back(field);
        if(row.size()!=columns) throw std::runtime_error("columns");
        rows.push_back(row);
    }
    if(rows.empty()) throw std::runtime_error(path);
    return rows;
}
struct Times { double setup=0,unit=0; std::string seed; };
struct Stat {
    double sum=0,sq=0;
    void add(double x){sum+=x;sq+=x*x;}
    double half()const{return 2.200985*std::sqrt(std::max(0.,sq-sum*sum/12)/132);}
};
int main(int argc,char** argv){
    if(argc<3) return 1;
    auto bounds=read(argv[1],"b,ref,bins,depth,lower,upper,widthPctUpper,average,inside");
    std::cout<<std::setprecision(12)<<"file,b,se,block,setupDiff,unitRatio,winBelow,loseAbove,dMin,dMax\n";
    std::cerr<<std::setprecision(10)<<"file,b,se,Bmin,Bmax,Tmin,Tmax,ratio,winBelow,loseAbove,dMin,halfMin,dMax,halfMax,wins,losses,unclear\n";
    for(int a=2;a<argc;++a){
        auto runs=read(argv[a],"block,b,seed,ref,H,setup,mc,total,mean,se,z,minF,minW,maxW");
        if(runs.size()!=48) return 2;
        for(double b:{0.113,0.237}){
            double lo[2]{},hi[2]{};
            for(const auto& r:bounds) if(std::stod(r[0])==b && r[2]=="256" && r[3]=="96"){
                int j=std::stoi(r[1]);
                if(j<0 || j>1 || lo[j]!=0) return 3;
                lo[j]=std::stod(r[4]); hi[j]=std::stod(r[5]);
            }
            if(!(lo[0]>0 && lo[0]<=hi[0] && hi[0]<lo[1] && lo[1]<=hi[1])) return 4;
            std::array<std::array<Times,2>,12> pairs{};
            for(const auto& r:runs) if(std::stod(r[1])==b){
                auto& t=pairs.at(std::stoi(r[0])).at(std::stoi(r[3]));
                if(!t.seed.empty()) return 5;
                t={std::stod(r[5]),std::stod(r[6])/std::stod(r[4]),r[2]};
            }
            for(double se:{2e-6,1e-6,5e-7}){
                double bl=std::ceil(lo[0]/(se*se)),bu=std::ceil(hi[0]/(se*se));
                double tl=std::ceil(lo[1]/(se*se)),tu=std::ceil(hi[1]/(se*se));
                Stat dmin,dmax;
                double ratio=0,win=0,lose=0;
                int wins=0,losses=0,idx=0;
                for(const auto& pair:pairs){
                    const auto& B=pair[0]; const auto& T=pair[1];
                    if(B.seed!=T.seed || !(B.unit>0 && T.unit>0)) return 6;
                    double s=T.setup-B.setup,r=T.unit/B.unit;
                    double l=s+tl*T.unit-bu*B.unit,u=s+tu*T.unit-bl*B.unit;
                    double w=(bl-s/B.unit)/tu,q=(bu-s/B.unit)/tl;
                    if(!(w<=q && l<=u && (r<w)==(u<0) && (r>q)==(l>0))) return 7;
                    wins+=u<0; losses+=l>0;
                    ratio+=r; win+=w; lose+=q; dmin.add(l); dmax.add(u);
                    std::cout<<argv[a]<<','<<b<<','<<se<<','<<idx++<<','<<s<<','<<r<<','<<w<<','<<q<<','<<l<<','<<u<<'\n';
                }
                std::cerr<<argv[a]<<','<<b<<','<<se<<','<<bl<<','<<bu<<','<<tl<<','<<tu<<','
                         <<ratio/12<<','<<win/12<<','<<lose/12<<','<<dmin.sum/12<<','<<dmin.half()<<','
                         <<dmax.sum/12<<','<<dmax.half()<<','<<wins<<','<<losses<<','<<12-wins-losses<<'\n';
            }
        }
    }
}
