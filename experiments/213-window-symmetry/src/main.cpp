#define SIDES_LIBRARY
#include "../../212-window-sides/src/main.cpp"
#include <sstream>

static int project(int j){return j<0?-1:j%256;}
static bool symmetric(const std::vector<Row>& rows,const Vec& f,const Vec& h,const Vec& W,const Vec& v){
    if(rows.size()!=4096) return false;
    for(int i=0;i<4096;++i){
        int j=project(i);
        if(rows[i].s!=rows[j].s || f[i]!=f[j] || h[i]!=h[j] || W[i]!=W[j] || v[i]!=v[j]) return false;
        for(int d=0;d<6;++d)
            if(project(rows[i].dst[d])!=project(rows[j].dst[d])) return false;
    }
    return true;
}

template<bool deep,bool lower=false>
static void folded(double b,int ref,const std::vector<Row>& rows,const Vec& f,
                   const Vec& h,const Vec& W,double eps,int src,const Vec& v,
                   double err,double fixed){
    auto negative=rows;
    negative.back().dst[0]=-1;
    if(symmetric(negative,f,h,W,v)) std::abort();
    auto start=std::chrono::steady_clock::now();
    if(!symmetric(rows,f,h,W,v)) std::abort();
    std::vector<Row> plane(rows.begin(),rows.begin()+256);
    for(auto& row:plane) for(int& j:row.dst) j=project(j);
    double check=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    std::ostringstream capture;
    auto* saved=std::cerr.rdbuf(capture.rdbuf());
    measure<deep,lower>(b,ref,plane,f,h,W,eps,project(src),v,err,fixed);
    std::cerr.rdbuf(saved);
    std::istringstream in(capture.str());
    std::string line;
    while(std::getline(in,line)) std::cerr<<line<<','<<check<<'\n';
}
#ifndef FOLD_LIBRARY
int main(){
    std::cerr<<std::setprecision(17)<<"b,ref,bins,split,depth,crosses,gaps,used,bound,dropPct,setup_ms,solve_ms,check_ms\n";
    return runOutward(folded<false>);
}
#endif
