#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <iomanip>
#include <string>
#include <chrono>
#include <cstdint>
#include <algorithm>
#include <numeric>

struct Params {
    int L = 20;          // box length (cells)
    int N0 = 200;        // reference particle count
    int warmup = 2000;   // warmup steps
    int measure = 2000;  // measurement steps
    int runs = 20;       // independent runs per variant
    double pColl = 0.5;  // collision probability per cell with >=2 particles
    std::uint64_t baseSeed = 20261223ULL;
};

struct Stats {
    double flux = 0.0;        // right-wall hits per step (averaged over measurement)
    double particleCount = 0; // average N
    double momentum = 0.0;    // average total momentum
};

// one DSMC run: N particles, collision prob pColl (scaled), reflecting walls
static Stats runDSMC(int N, double pColl, std::uint64_t seed, const Params& p) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    // init: uniform positions, velocities +/-1
    std::vector<double> x(N), v(N);
    for (int i = 0; i < N; ++i) {
        x[i] = U(rng) * p.L;
        v[i] = (U(rng) < 0.5) ? -1.0 : +1.0;
    }
    double fluxAcc = 0.0;
    double countAcc = 0.0;
    double momAcc = 0.0;
    int totalSteps = p.warmup + p.measure;
    for (int step = 0; step < totalSteps; ++step) {
        // free stream
        for (int i = 0; i < N; ++i) {
            x[i] += v[i];
            // reflecting walls
            if (x[i] < 0.0) { x[i] = -x[i]; v[i] = +1.0; }
            if (x[i] > p.L) { x[i] = 2.0 * p.L - x[i]; v[i] = -1.0; fluxAcc += (step >= p.warmup) ? 1.0 : 0.0; }
        }
        // collisions: cell-based, swap velocities of random pairs
        // build cell lists
        std::vector<std::vector<int>> cells(p.L);
        for (int i = 0; i < N; ++i) {
            int c = (int)x[i];
            if (c < 0) c = 0;
            if (c >= p.L) c = p.L - 1;
            cells[c].push_back(i);
        }
        for (int c = 0; c < p.L; ++c) {
            if (cells[c].size() >= 2 && U(rng) < pColl) {
                // pick random pair
                int a = static_cast<int>(U(rng) * cells[c].size());
                int b = static_cast<int>(U(rng) * cells[c].size());
                if (a == b) { if (b + 1 < (int)cells[c].size()) ++b; else if (b > 0) --b; }
                if (a != b) {
                    int ia = cells[c][a], ib = cells[c][b];
                    std::swap(v[ia], v[ib]);
                }
            }
        }
        if (step >= p.warmup) {
            countAcc += N;
            double mom = 0.0;
            for (int i = 0; i < N; ++i) mom += v[i];
            momAcc += mom;
        }
    }
    Stats st;
    st.flux = fluxAcc / p.measure;
    st.particleCount = countAcc / p.measure;
    st.momentum = momAcc / p.measure;
    return st;
}

int main() {
    Params p;
    std::mt19937_64 rng(p.baseSeed);
    std::cout << "Exp012: DSMC toy - naive particle removal biases steady-state flux\n";
    std::cout << "L=" << p.L << " N0=" << p.N0 << " warmup=" << p.warmup
              << " measure=" << p.measure << " runs=" << p.runs
              << " pColl=" << p.pColl << " baseSeed=" << p.baseSeed << "\n";
    std::cout << std::setprecision(6) << std::fixed;

    // Variant 0: no-VR reference (N=N0)
    double f0sum = 0, f0sq = 0;
    double c0sum = 0, m0sum = 0;
    for (int r = 0; r < p.runs; ++r) {
        Stats st = runDSMC(p.N0, p.pColl, p.baseSeed + r * 1000 + 1, p);
        f0sum += st.flux; f0sq += st.flux * st.flux;
        c0sum += st.particleCount; m0sum += st.momentum;
    }
    double f0mean = f0sum / p.runs;
    double f0var = (f0sq - f0sum * f0sum / p.runs) / (p.runs - 1);
    if (f0var < 0) f0var = 0;
    double f0se = std::sqrt(f0var / p.runs);
    double c0mean = c0sum / p.runs;
    double m0mean = m0sum / p.runs;

    // Variant 1: naive removal (N=0.8*N0), same pColl -> particle count drops, collision rate drops
    int N1 = (int)(0.8 * p.N0);
    double f1sum = 0, f1sq = 0;
    double c1sum = 0, m1sum = 0;
    for (int r = 0; r < p.runs; ++r) {
        Stats st = runDSMC(N1, p.pColl, p.baseSeed + r * 1000 + 2, p);
        f1sum += st.flux; f1sq += st.flux * st.flux;
        c1sum += st.particleCount; m1sum += st.momentum;
    }
    double f1mean = f1sum / p.runs;
    double f1var = (f1sq - f1sum * f1sum / p.runs) / (p.runs - 1);
    if (f1var < 0) f1var = 0;
    double f1se = std::sqrt(f1var / p.runs);
    double c1mean = c1sum / p.runs;
    double m1mean = m1sum / p.runs;

    // Variant 2: compensated removal (N=0.8*N0, pColl scaled by N0/N1) -> try to restore collision rate
    double pComp = p.pColl * ((double)p.N0 / N1);
    double f2sum = 0, f2sq = 0;
    double c2sum = 0, m2sum = 0;
    for (int r = 0; r < p.runs; ++r) {
        Stats st = runDSMC(N1, pComp, p.baseSeed + r * 1000 + 3, p);
        f2sum += st.flux; f2sq += st.flux * st.flux;
        c2sum += st.particleCount; m2sum += st.momentum;
    }
    double f2mean = f2sum / p.runs;
    double f2var = (f2sq - f2sum * f2sum / p.runs) / (p.runs - 1);
    if (f2var < 0) f2var = 0;
    double f2se = std::sqrt(f2var / p.runs);
    double c2mean = c2sum / p.runs;
    double m2mean = m2sum / p.runs;

    std::cout << "\n=== Results (right-wall flux, particles/step) ===\n";
    std::cout << "| variant | N | pColl | flux mean | SE | flux z vs no-VR | particleCount | momentum |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    std::cout << "| no-VR (reference) | " << p.N0 << " | " << p.pColl << " | " << f0mean
              << " | " << f0se << " | 0 (ref) | " << c0mean << " | " << m0mean << " |\n";
    std::cout << "| naive-kill (N reduced) | " << N1 << " | " << p.pColl << " | " << f1mean
              << " | " << f1se << " | " << ((f1mean - f0mean) / std::sqrt(f0se * f0se + f1se * f1se))
              << " | " << c1mean << " | " << m1mean << " |\n";
    std::cout << "| compensated (N reduced, pColl scaled) | " << N1 << " | " << pComp << " | " << f2mean
              << " | " << f2se << " | " << ((f2mean - f0mean) / std::sqrt(f0se * f0se + f2se * f2se))
              << " | " << c2mean << " | " << m2mean << " |\n";

    std::cout << "\ninterpretation:\n";
    std::cout << "- no-VR reference flux = " << f0mean << " (SE " << f0se << ").\n";
    std::cout << "- naive-kill flux = " << f1mean << " (SE " << f1se << ").\n";
    std::cout << "  Removing particles changes the collision rate and density, so the steady-state\n";
    std::cout << "  flux differs from the reference. This is the obstruction: in nuclear MC, killing a\n";
    std::cout << "  particle and boosting survivors preserves the expected score because particles are\n";
    std::cout << "  independent and linear. In DSMC, particles collide and exchange momentum/energy,\n";
    std::cout << "  so removing particles changes the dynamics. Naive RR biases the result.\n";
    std::cout << "- compensated flux = " << f2mean << " (SE " << f2se << ").\n";
    std::cout << "  Scaling the collision probability by N0/N partially compensates, but particle count\n";
    std::cout << "  is still reduced, so momentum/energy conservation and density profile may still differ.\n";
    std::cout << "  Full conservative VR in DSMC requires weighting collision probabilities and\n";
    std::cout << "  preserving total mass/momentum/energy per cell, which is non-trivial.\n";
    std::cout << "\nconservation notes:\n";
    std::cout << "- no-VR: particleCount=" << c0mean << " (should be " << p.N0 << "), momentum=" << m0mean << ".\n";
    std::cout << "- naive-kill: particleCount=" << c1mean << " (reduced), momentum=" << m1mean << ".\n";
    std::cout << "- compensated: particleCount=" << c2mean << " (reduced), momentum=" << m2mean << ".\n";
    std::cout << "  Naive removal breaks particle count (mass conservation). Momentum may be approximately\n";
    std::cout << "  conserved if removed particles' velocities are random, but the collision rate changes.\n";
    return 0;
}
