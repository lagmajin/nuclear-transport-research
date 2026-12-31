#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Row=std::vector<std::string>;
static std::vector<Row> read(const char* path){
    std::ifstream in(path);
    std::string line;
    if(!std::getline(in,line) || line!="block,b,seed,ref,H,setup,mc,total,mean,se,z,minF,minW,maxW")
        throw std::runtime_error(std::string("header: ")+path);
    std::vector<Row> rows;
    while(std::getline(in,line)){
        Row r;
        std::istringstream s(line);
        for(std::string x;std::getline(s,x,',');) r.push_back(x);
        if(r.size()!=14) throw std::runtime_error("columns");
        double setup=std::stod(r[5]),mc=std::stod(r[6]),t=std::stod(r[7]);
        if(!(setup>0 && mc>0 && std::abs(setup+mc-t)<1e-5)) throw std::runtime_error("timing");
        rows.push_back(r);
    }
    if(rows.size()!=48) throw std::runtime_error("row count");
    return rows;
}

int main(int argc,char** argv) try {
    if(argc<3) return 2;
    auto base=read(argv[1]);
    std::cout<<"file,b,ref,matched,original_ms,replay_ms,change_pct,rms_pair_change_ms\n";
    for(int k=2;k<argc;++k){
        auto run=read(argv[k]);
        for(size_t i=0;i<run.size();++i)
            for(int j:{0,1,2,3,4,8,9,10,11,12,13})
                if(run[i][j]!=base[i][j])
                    throw std::runtime_error(std::string(argv[k])+" row "+std::to_string(i+2)+" field "+std::to_string(j+1));
        for(auto b:{"0.113","0.237"}) for(auto ref:{"0","1"}){
            int n=0;
            double x=0,y=0,sq=0;
            for(size_t i=0;i<run.size();++i){
                if(run[i][1]!=b || run[i][3]!=ref) continue;
                double a=std::stod(base[i][7]),c=std::stod(run[i][7]);
                x+=a; y+=c; sq+=(c-a)*(c-a); ++n;
            }
            if(n!=12) throw std::runtime_error("group size");
            std::cout<<argv[k]<<','<<b<<','<<ref<<','<<n<<','<<x/n<<','<<y/n<<','
                     <<100*(y/x-1)<<','<<std::sqrt(sq/n)<<'\n';
        }
    }
    return 0;
} catch(const std::exception& e){
    std::cerr<<e.what()<<'\n';
    return 1;
}
