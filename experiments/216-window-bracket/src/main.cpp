#define FOLD_LIBRARY
#include "../../213-window-symmetry/src/main.cpp"

int main(){
    std::cerr<<std::setprecision(17)<<"b,ref,bins,split,depth,crosses,gaps,used,lower,belowFixedPct,setup_ms,solve_ms,check_ms\n";
    return runOutward(folded<true,true>);
}
