#define MERGE_LIBRARY
#include "../../210-window-merge/src/main.cpp"

int main(){
    std::cerr<<"bins,b,ref,depth,nodes,cross,raw,best,dropPct,extra_ms\n";
    return runOutward([](const auto&... args){
        for(int bins:{1,2,4,8}) grouped(bins,true,args...);
    });
}
