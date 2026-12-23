#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <iomanip>
#include <string>
#include <chrono>
#include <cstdint>
#include <limits>
#include <algorithm>

struct Params {
    int L = 12;
    double a = 0.10;
    int source = 6;
    long long histories = 2000000;
    double rrLower = 0.05;
    double rrSurvive = 0.20;
    std::uint64_t baseSeed = 20261223ULL;
};

enum class Method { Analog, ImplicitCapture, ImplicitCaptureRR, BiasedNoWeight };

struct Trial {
    double score;
    long long collisions;
};

struct Result {
    std::string name;
    double mean;
    double se;
    double ci95;
    double bias;
    double z;
    double collPerHist;
    double usPerHist;
    double fom;
    bool biased;
    std::uint64_t seed;
};

static std::vector<double> solveTransmission(int L, double s) {
    const int n = L;
    std::vector<double> diag(n, 1.0);
    std::vector<double> lower(n, -s / 2.0);
    std::vector<double> upper(n, -s / 2.0);
    std::vector<double> rhs(n, 0.0);
    rhs[n - 1] = s / 2.0;

    std::vector<double> cp(n, 0.0);
    std::vector<double> dp(n, 0.0);
    std::vector<double> x(n, 0.0);

    cp[0] = upper[0] / diag[0];
    dp[0] = rhs[0] / diag[0];
    for (int i = 1; i < n; ++i) {
        double denom = diag[i] - lower[i] * cp[i - 1];
        if (i < n - 1) cp[i] = upper[i] / denom;
        dp[i] = (rhs[i] - lower[i] * dp[i - 1]) / denom;
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }
    return x;
}

static Trial runTrial(Method method, std::mt19937_64& rng, const Params& p) {
    const double s = 1.0 - p.a;
    std::uniform_real_distribution<double> U(0.0, 1.0);

    int pos = p.source;
    double w = 1.0;
    long long collisions = 0;

    while (true) {
        ++collisions;

        if (method == Method::Analog && U(rng) < p.a) {
            return {0.0, collisions};
        }

        if (method == Method::ImplicitCapture ||
            method == Method::ImplicitCaptureRR) {
            w *= s;
        }

        int d = (U(rng) < 0.5) ? -1 : +1;
        int np = pos + d;

        if (np == 0) {
            return {0.0, collisions};
        }
        if (np == p.L + 1) {
            return {w, collisions};
        }

        pos = np;

        if (method == Method::ImplicitCaptureRR && w < p.rrLower) {
            double pSurvive = w / p.rrSurvive;
            if (U(rng) < pSurvive) {
                w = p.rrSurvive;
            } else {
                return {0.0, collisions};
            }
        }
    }
}

int main() {
    Params p;
    const double s = 1.0 - p.a;

    std::vector<double> solved = solveTransmission(p.L, s);
    std::vector<double> T(p.L + 2, 0.0);
    T[0] = 0.0;
    for (int i = 1; i <= p.L; ++i) T[i] = solved[i - 1];
    T[p.L + 1] = 1.0;

    const double tRef = T[p.source];
    const double gambler = static_cast<double>(p.source) / (p.L + 1);

    std::cout << "Exp001: implicit capture / Russian roulette weight-correction check\n";
    std::cout << "L=" << p.L << " a=" << p.a << " s=" << s
              << " source=" << p.source << " H=" << p.histories
              << " rrLower=" << p.rrLower << " rrSurvive=" << p.rrSurvive
              << " baseSeed=" << p.baseSeed << "\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref (tridiagonal solve) = " << tRef << "\n";
    std::cout << "gambler no-absorption s0/(L+1) = " << gambler << "\n\n";

    struct Def { Method method; const char* name; bool biased; std::uint64_t seed; };
    std::vector<Def> defs = {
        {Method::Analog, "Analog", false, p.baseSeed + 1},
        {Method::ImplicitCapture, "ImplicitCapture", false, p.baseSeed + 2},
        {Method::ImplicitCaptureRR, "ImplicitCapture+RR", false, p.baseSeed + 3},
        {Method::BiasedNoWeight, "BiasedNoCorrection", true, p.baseSeed + 4},
    };

    std::vector<Result> results;

    std::cout << "| method | mean | SE | CI95_half | bias_vs_Tref | z | coll_per_hist | us_per_hist | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        long long collisions = 0;
        double sum = 0.0;
        double sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            Trial tr = runTrial(d.method, rng, p);
            collisions += tr.collisions;
            sum += tr.score;
            sumSq += tr.score * tr.score;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double ci = 1.96 * se;
        double bias = mean - tRef;
        double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
        double usPerHist = (sec * 1e6) / p.histories;
        double fom = (mean > 0.0 && se > 0.0 && sec > 0.0)
                         ? (mean * mean) / (se * se * sec)
                         : 0.0;

        results.push_back({d.name, mean, se, ci, bias, z,
                           static_cast<double>(collisions) / p.histories,
                           usPerHist, fom, d.biased, d.seed});

        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << ci
                  << " | " << bias << " | " << z << " | "
                  << (static_cast<double>(collisions) / p.histories) << " | "
                  << usPerHist << " | " << fom << " |\n";
    }

    std::cout << "\nchecks (rough, finite-sample CLT thresholds):\n";
    for (const Result& r : results) {
        if (!r.biased) {
            bool ok = std::fabs(r.z) <= 3.0;
            std::cout << "- " << r.name << ": z=" << r.z
                      << " mean=" << r.mean << " T_ref=" << tRef
                      << " -> " << (ok ? "OK (within ~3 SE of reference)" : "CHECK FAILED")
                      << "\n";
        }
    }
    const Result& biased = results.back();
    bool biasedMatchesGambler = std::fabs(biased.mean - gambler) <= 3.0 * biased.se;
    bool biasedFarFromRef = std::fabs(biased.mean - tRef) > 5.0 * biased.se;
    std::cout << "- BiasedNoCorrection: mean=" << biased.mean
              << " gambler=" << gambler << " T_ref=" << tRef
              << " matches_gambler=" << (biasedMatchesGambler ? "yes" : "no")
              << " clearly_biased_vs_Tref=" << (biasedFarFromRef ? "yes" : "no")
              << "\n";

    return 0;
}
