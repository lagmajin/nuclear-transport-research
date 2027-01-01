#define PAIR_LIBRARY
#include "../../221-window-root-pairs/src/main.cpp"

int main(){
    // Ceiling of Exp221 mean estimated pair counts, rounded up to 1000.
    constexpr int budget[3][2]={{1197000,139000},{1060000,123000},{831000,91000}};
    return pairs(budget,true);
}
