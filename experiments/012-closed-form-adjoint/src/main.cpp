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
    int L = 16;
    int source = 3;
    long long histories = 200000;
    double qConst = 0.75;
    double qClampLo = 0.05;
    double qClampHi = 0.95;
    std::uint64_t baseSeed = 20261223ULL;
};

struct Counters { long long collisions = 0; };

struct Result {
    std::string name;
    double mean, se, bias, z;
    double collPerRoot, usPerRoot, fom;
    double setupUs;
    std::uint64_t seed;
};

static std::vector<double> buildSurvival(int L) {
    std::vector<double> s(L + 2, 0.0);
    for (int i = 1; i <= L; ++i) {
        double a = (i <= 5 || i >= 12) ? 0.05 : 0.20;
        s[i] = 1.0 - a;
    }
    return s;
}

static std::vector<double> solveAdjoint(const std::vector<double>& s, int L) {
    const int n = L;
    std::vector<double> diag(n, 1.0), lower(n, 0.0), upper(n, 0.0), rhs(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double si = s[i + 1];
        lower[i] = -si / 2.0;
        upper[i] = -si / 2.0;
    }
    rhs[n - 1] = s[L] / 2.0;
    std::vector<double> cp(n, 0.0), dp(n, 0.0), x(n, 0.0);
    cp[0] = upper[0] / diag[0];
    dp[0] = rhs[0] / diag[0];
    for (int i = 1; i < n; ++i) {
        double denom = diag[i] - lower[i] * cp[i - 1];
        if (i < n - 1) cp[i] = upper[i] / denom;
        dp[i] = (rhs[i] - lower[i] * dp[i - 1]) / denom;
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) x[i] = dp[i] - cp[i] * x[i + 1];
    std::vector<double> T(L + 2, 0.0);
    T[0] = 0.0;
    for (int i = 1; i <= L; ++i) T[i] = x[i - 1];
    T[L + 1] = 1.0;
    return T;
}

static double analogTrial(std::mt19937_64& rng, const Params& p,
                          const std::vector<double>& s, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int pos = p.source;
    while (true) {
        ++coll;
        double absorb = 1.0 - s[pos];
        if (U(rng) < absorb) return 0.0;
        int d = (U(rng) < 0.5) ? -1 : +1;
        int np = pos + d;
        if (np == 0) return 0.0;
        if (np == p.L + 1) return 1.0;
        pos = np;
    }
}

static double icTrial(std::mt19937_64& rng, const Params& p,
                      const std::vector<double>& s, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int pos = p.source;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= s[pos];
        int d = (U(rng) < 0.5) ? -1 : +1;
        int np = pos + d;
        if (np == 0) return 0.0;
        if (np == p.L + 1) return w;
        pos = np;
    }
}

// dirBias: I unused if dirMode==0 (const q); clip only for adjoint mode
static double dirBiasTrial(std::mt19937_64& rng, const Params& p,
                           const std::vector<double>& s,
                           const std::vector<double>& I,
                           int dirMode, bool clip, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int pos = p.source;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= s[pos];
        double u = U(rng);
        int d;
        if (dirMode == 0) {
            if (u < p.qConst) {
                d = +1;
                w *= (0.5 / p.qConst);
            } else {
                d = -1;
                w *= (0.5 / (1.0 - p.qConst));
            }
        } else {
            double denom = I[pos - 1] + I[pos + 1];
            double q = (denom > 0.0) ? (I[pos + 1] / denom) : 0.5;
            if (clip) {
                if (q < p.qClampLo) q = p.qClampLo;
                if (q > p.qClampHi) q = p.qClampHi;
            } else {
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
            }
            if (u < q) {
                d = +1;
                w *= (0.5 / q);
            } else {
                d = -1;
                w *= (0.5 / (1.0 - q));
            }
        }
        int np = pos + d;
        if (np == 0) return 0.0;
        if (np == p.L + 1) return w;
        pos = np;
    }
}

int main() {
    Params p;
    std::vector<double> s = buildSurvival(p.L);
    std::vector<double> T = solveAdjoint(s, p.L);
    const double tRef = T[p.source];

    // cheap approximations
    std::vector<double> Iexp(p.L + 2, 0.0);
    for (int i = 1; i <= p.L; ++i) Iexp[i] = std::exp(-0.5 * (p.L + 1 - i));
    Iexp[0] = 0.0; Iexp[p.L + 1] = 1.0;
    std::vector<double> Ilin(p.L + 2, 0.0);
    for (int i = 1; i <= p.L; ++i) Ilin[i] = static_cast<double>(i) / (p.L + 1);
    Ilin[0] = 0.0; Ilin[p.L + 1] = 1.0;

    // setup timing
    auto ts0 = std::chrono::steady_clock::now();
    std::vector<double> Tsolve = solveAdjoint(s, p.L);
    auto ts1 = std::chrono::steady_clock::now();
    double setupExactUs = std::chrono::duration<double, std::micro>(ts1 - ts0).count();

    std::cout << "Exp012: closed-form approximate adjoint for direction biasing (computation saving)\n";
    std::cout << "L=" << p.L << " source=" << p.source << " H=" << p.histories
              << " qConst=" << p.qConst << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "regions a: 1-5:0.05, 6-11:0.20, 12-16:0.05 (s=1-a)\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref = " << tRef << "\n";
    std::cout << "setup time exact adjoint (tridiagonal solve): " << setupExactUs << " us\n";
    std::cout << "setup time approx (exp/linear): ~0 us (O(1) per node)\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-exp-decay", 3, p.baseSeed + 4},
        {"DirBias-linear", 4, p.baseSeed + 5},
        {"DirBias-const-q0.75", 5, p.baseSeed + 6},
    };

    std::vector<Result> results;
    std::cout << "| method | mean | SE | z | coll/root | us/root (MC only) | setup (us) | total us/root | FOM (MC only) | FOM (incl setup) |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        long long coll = 0;
        double sum = 0.0, sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            double sc = 0.0;
            if (d.kind == 0) sc = analogTrial(rng, p, s, coll);
            else if (d.kind == 1) sc = icTrial(rng, p, s, coll);
            else if (d.kind == 2) sc = dirBiasTrial(rng, p, s, T, 1, false, coll);
            else if (d.kind == 3) sc = dirBiasTrial(rng, p, s, Iexp, 1, false, coll);
            else if (d.kind == 4) sc = dirBiasTrial(rng, p, s, Ilin, 1, false, coll);
            else sc = dirBiasTrial(rng, p, s, T, 0, false, coll); // const q, I unused
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tRef;
        double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
        double collPerRoot = static_cast<double>(coll) / p.histories;
        double usPerRoot = (sec * 1e6) / p.histories;
        double setupUs = (d.kind == 2) ? setupExactUs : 0.0;
        double totalUsPerRoot = usPerRoot + setupUs / p.histories;
        double fomMc = (mean > 0.0 && se > 0.0 && sec > 0.0)
                           ? (mean * mean) / (se * se * sec) : 0.0;
        double totalSec = sec + setupUs / 1e6;
        double fomTotal = (mean > 0.0 && se > 0.0 && totalSec > 0.0)
                              ? (mean * mean) / (se * se * totalSec) : 0.0;

        results.push_back({d.name, mean, se, bias, z, collPerRoot, usPerRoot, fomMc,
                           setupUs, d.seed});

        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                  << " | " << collPerRoot << " | " << usPerRoot << " | " << setupUs
                  << " | " << totalUsPerRoot << " | " << fomMc << " | " << fomTotal << " |\n";
    }

    std::cout << "\nchecks (finite-sample CLT, |z|<=3 OK):\n";
    for (const Result& r : results) {
        bool ok = std::fabs(r.z) <= 3.0;
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_ref=" << tRef
                  << " z=" << r.z << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
    }
    std::cout << "\nnote: DirBias-exact uses I=T (tridiagonal solve, O(N) setup).\n";
    std::cout << "      DirBias-exp-decay uses I=exp(-0.5*(L+1-i)) (O(1) per node, no solve).\n";
    std::cout << "      DirBias-linear uses I=i/(L+1) (O(1) per node, no solve).\n";
    std::cout << "      DirBias-const uses constant q=0.75 (no adjoint needed at all).\n";
    std::cout << "      FOM (MC only) excludes setup cost. FOM (incl setup) includes tridiagonal solve.\n";
    std::cout << "      In 1D setup cost is negligible (microseconds); the comparison is on per-history FOM.\n";
    std::cout << "      In 2D/3D, exact adjoint solve is O(N^3) or iterative; cheap approximations may win\n";
    std::cout << "      on total cost despite worse per-history FOM. This is the computation-saving tradeoff.\n";
    return 0;
}
