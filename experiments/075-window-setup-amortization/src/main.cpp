#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct Case {
    std::string name;
    double fieldUs, totalOffUs, totalWindowUs;
};

int main() {
    const std::vector<Case> cases = {
        {"source x=4", 2133.800, 2481.160, 2432.394},
        {"source x=8", 2018.200, 9312.463, 9542.687},
        {"source x=12", 2023.800, 2359.943, 2406.302},
    };
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Exp075: shared field cost across repeated queries\n";
    std::cout << "Illustrative projection from single Exp074 timings.\n";
    for (const auto& c : cases) {
        const double off = c.totalOffUs - c.fieldUs;
        const double window = c.totalWindowUs - c.fieldUs;
        std::cout << "\n--- " << c.name << " ---\n";
        std::cout << "field_us=" << c.fieldUs << ", off_query_us=" << off
                  << ", window_query_us=" << window << "\n";
        for (int k : {1, 100, 1000, 10000}) {
            const double totalOff = c.fieldUs + k * off;
            const double totalWindow = c.fieldUs + k * window;
            std::cout << "queries=" << k << ", total_off_us=" << totalOff
                      << ", total_window_us=" << totalWindow
                      << ", speedup=" << totalOff / totalWindow << "\n";
        }
    }
}
