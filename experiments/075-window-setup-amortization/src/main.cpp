#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct Case {
    std::string name;
    double setupUs;
    double hOff, usOff;
    double hWin, usWin;
};

int main() {
    // Exp074 measured setup + 50k-history throughput and estimated H for 1% rel error.
    const std::vector<Case> cases = {
        {"source x=4", 21936.5, 274.0, 0.688, 267.0, 0.654},
        {"source x=8", 23947.0, 3695.0, 1.050, 3335.0, 1.168},
        {"source x=12", 23870.5, 187.0, 0.645, 184.0, 0.639},
    };
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Exp075: amortization of setup across repeated source queries\n";
    std::cout << "Assumes the same medium/target field can be reused across queries.\n";
    for (const Case& c : cases) {
        const double offPerQuery = c.hOff * c.usOff;
        const double winPerQuery = c.hWin * c.usWin;
        std::cout << "\n--- " << c.name << " ---\n";
        std::cout << "setup_us=" << c.setupUs << ", off_query_us=" << offPerQuery
                  << ", window_query_us=" << winPerQuery << "\n";
        if (winPerQuery >= offPerQuery) {
            std::cout << "break_even_queries=none (window query is not faster)\n";
            continue;
        }
        const double k = std::ceil(c.setupUs / (offPerQuery - winPerQuery));
        std::cout << "break_even_queries=" << k << "\n";
        for (int q : {1, 100, 1000, 10000}) {
            const double off = q * offPerQuery;
            const double win = c.setupUs + q * winPerQuery;
            std::cout << "queries=" << q << ", total_off_us=" << off
                      << ", total_window_us=" << win << ", speedup=" << off / win << "\n";
        }
    }
}
