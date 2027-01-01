#define SHARED_LIBRARY
#include "../../227-window-shared/src/main.cpp"

int main(int argc,char** argv){
    if(argc!=2) return 1;
    std::map<double,std::array<double,2>> lower;
    std::ifstream in(argv[1]);
    std::string line;
    if(!std::getline(in,line) || line.find("\"lower\",\"upper\"")==std::string::npos) return 2;
    while(std::getline(in,line)){
        line.erase(std::remove(line.begin(),line.end(),'"'),line.end());
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream s(line);
        double b,l,u;
        int ref,bins,depth;
        if(!(s>>b>>ref>>bins>>depth>>l>>u) || !(0<l && l<u)) return 3;
        if(bins==256 && depth==96){
            lower[b].at(ref)=l;
            upper[b].at(ref)=u;
        }
    }
    std::cerr<<std::setprecision(17)<<"b,bins,depth,commonLower,commonUpper,diffLower,diffUpper,ms\n";
    return runOutward([&](const auto&... args){
        std::map<std::pair<int,int>,std::pair<double,double>> prev;
        shared<false>([&](double,int n,int k,double x,double ms){prev[{n,k}]={x,ms};},args...);
        shared<true>([&](double b,int n,int k,double y,double ms){
            auto [x,t]=prev.at({n,k});
            auto L=lower.at(b),U=upper.at(b);
            I range=I(L[0],U[0])+I(L[1],U[1])-I(2)*I(x,y);
            if(!(0<x && x<=y && range.h>0 && L[0]>0 && L[1]>0)) std::abort();
            std::cerr<<b<<','<<n<<','<<k<<','<<x<<','<<y<<','<<std::max(0.,range.l)<<','<<range.h<<','<<t+ms<<'\n';
        },args...);
    });
}
