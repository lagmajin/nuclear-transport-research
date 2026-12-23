#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <iomanip>
#include <string>
#include <chrono>
#include <cstdint>
#include <limits>
#include <array>
#include <utility>
#include <algorithm>

struct Params {
    int L = 16;
    int source = 3;
    long long histories = 200000;
    double cLow = 0.5;
    double cUp = 2.0;
    double qConst = 0.75;
    double qClampLo = 0.05;
    double qClampHi = 0.95;
    std::uint64_t baseSeed = 20261223ULL;
};

struct Counters {
    long long collisions = 0;
    long long rrKill = 0;
    long long rrSurvive = 0;
    long long splitEvents = 0;
    long long daughters = 0;
    long long overflow = 0;
};

struct Result {
    std::string name;
    double mean, se, bias, z;
    double collPerRoot, usPerRoot, fom;
    long long rrKill, rrSurvive, splitEvents;
    double daugPerRoot;
    long long overflow;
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

// dirMode: 0 = constant q, 1 = adjoint-driven q = I[pos+1]/(I[pos-1]+I[pos+1]) (clamped)
// window: apply m=wI RR/split if true
static double nonAnalogTrial(std::mt19937_64& rng, const Params& p,
                            const std::vector<double>& s,
                            const std::vector<double>& I, double K,
                            double cLow, double cUp, bool dirBias, int dirMode, bool window,
                            Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr int CAP = 1024;
    std::array<std::pair<int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int pp, double ww) {
        if (top < CAP) stk[top++] = {pp, ww};
        else ++cnt.overflow;
    };

    if (!window) {
        int pos = p.source;
        double w = 1.0;
        while (true) {
            ++cnt.collisions;
            w *= s[pos];
            double u = U(rng);
            int d;
            if (!dirBias) {
                d = (u < 0.5) ? -1 : +1;
            } else if (dirMode == 0) {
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
                if (q < p.qClampLo) q = p.qClampLo;
                if (q > p.qClampHi) q = p.qClampHi;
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

    push(p.source, 1.0);
    double score = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [pos, w] = stk[--top];
        bool alive = true;
        while (alive) {
            ++cnt.collisions;
            w *= s[pos];
            double u = U(rng);
            int d;
            if (!dirBias) {
                d = (u < 0.5) ? -1 : +1;
            } else if (dirMode == 0) {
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
                if (q < p.qClampLo) q = p.qClampLo;
                if (q > p.qClampHi) q = p.qClampHi;
                if (u < q) {
                    d = +1;
                    w *= (0.5 / q);
                } else {
                    d = -1;
                    w *= (0.5 / (1.0 - q));
                }
            }
            int np = pos + d;
            if (np == 0) {
                alive = false;
                break;
            }
            if (np == p.L + 1) {
                score += w;
                alive = false;
                break;
            }
            pos = np;

            double m = w * I[pos];
            if (m < mL) {
                double pSurvive = m / mS;
                if (U(rng) < pSurvive) {
                    w = mS / I[pos];
                    ++cnt.rrSurvive;
                } else {
                    ++cnt.rrKill;
                    alive = false;
                    break;
                }
            } else if (m > mU) {
                int n = static_cast<int>(std::ceil(m / mU));
                if (n < 2) n = 2;
                double wd = w / n;
                for (int k = 0; k < n; ++k) {
                    if (top < CAP) stk[top++] = {pos, wd};
                    else ++cnt.overflow;
                }
                ++cnt.splitEvents;
                cnt.daughters += n;
                alive = false;
                break;
            }
        }
    }
    return score;
}

int main() {
    Params p;
    std::vector<double> s = buildSurvival(p.L);
    std::vector<double> T = solveAdjoint(s, p.L);

    const double tRef = T[p.source];
    const double kExact = T[p.source];

    std::vector<double> Ilin(p.L + 2, 0.0);
    for (int i = 1; i <= p.L; ++i) Ilin[i] = static_cast<double>(i) / (p.L + 1);
    Ilin[p.L + 1] = 1.0;
    const double kLin = Ilin[p.source];

    std::cout << "Exp004: adjoint-driven direction biasing (exponential transform) vs constant q\n";
    std::cout << "L=" << p.L << " source=" << p.source << " H=" << p.histories
              << " cLow=" << p.cLow << " cUp=" << p.cUp << " qConst=" << p.qConst
              << " qClamp=[" << p.qClampLo << "," << p.qClampHi << "] baseSeed=" << p.baseSeed << "\n";
    std::cout << "regions a: 1-5:0.05, 6-11:0.20, 12-16:0.05 (s=1-a)\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(adjoint, source) = " << tRef << "\n";
    std::cout << "K_CADIS=T[source]=" << kExact << "  K_lin=I_lin[source]=" << kLin << "\n\n";

    struct Def {
        std::string name;
        int kind; // 0=Analog,1=IC,2=WW-CADIS,3=DirBias-const,4=DirBias-adjoint,5=DirBias-adjoint+WW,6=DirBias-adjoint-approx
        std::uint64_t seed;
    };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"WW-CADIS", 2, p.baseSeed + 3},
        {"DirBias-const-q0.75", 3, p.baseSeed + 4},
        {"DirBias-adjoint", 4, p.baseSeed + 5},
        {"DirBias-adjoint+WW", 5, p.baseSeed + 6},
        {"DirBias-adjoint-approx", 6, p.baseSeed + 7},
    };

    std::vector<Result> results;
    std::cout << "| method | mean | SE | z | coll/root | rrKill | rrSurv | splitEv | daug/root | us/root | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        Counters cnt;
        double sum = 0.0, sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            double sc = 0.0;
            if (d.kind == 0) sc = analogTrial(rng, p, s, cnt.collisions);
            else if (d.kind == 1) sc = nonAnalogTrial(rng, p, s, T, kExact, p.cLow, p.cUp, false, 0, false, cnt);
            else if (d.kind == 2) sc = nonAnalogTrial(rng, p, s, T, kExact, p.cLow, p.cUp, false, 0, true, cnt);
            else if (d.kind == 3) sc = nonAnalogTrial(rng, p, s, T, kExact, p.cLow, p.cUp, true, 0, false, cnt);
            else if (d.kind == 4) sc = nonAnalogTrial(rng, p, s, T, kExact, p.cLow, p.cUp, true, 1, false, cnt);
            else if (d.kind == 5) sc = nonAnalogTrial(rng, p, s, T, kExact, p.cLow, p.cUp, true, 1, true, cnt);
            else sc = nonAnalogTrial(rng, p, s, Ilin, kLin, p.cLow, p.cUp, true, 1, false, cnt);
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        // fix kind 3: it is const-q DirBias (no window). The above call used dirMode 0, window false -> correct (nonAnalogTrial ignores window flag's I usage when false; dirMode 0 => const q). Good.

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tRef;
        double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
        double collPerRoot = static_cast<double>(cnt.collisions) / p.histories;
        double usPerRoot = (sec * 1e6) / p.histories;
        double fom = (mean > 0.0 && se > 0.0 && sec > 0.0)
                         ? (mean * mean) / (se * se * sec) : 0.0;
        double daugPerRoot = static_cast<double>(cnt.daughters) / p.histories;

        results.push_back({d.name, mean, se, bias, z, collPerRoot, usPerRoot, fom,
                           cnt.rrKill, cnt.rrSurvive, cnt.splitEvents, daugPerRoot,
                           cnt.overflow, d.seed});

        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                  << " | " << collPerRoot << " | " << cnt.rrKill << " | " << cnt.rrSurvive
                  << " | " << cnt.splitEvents << " | " << daugPerRoot << " | "
                  << usPerRoot << " | " << fom << " |\n";
    }

    std::cout << "\nchecks (finite-sample CLT, |z|<=3 OK):\n";
    for (const Result& r : results) {
        bool ok = std::fabs(r.z) <= 3.0;
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_ref=" << tRef
                  << " z=" << r.z << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
        if (r.overflow > 0)
            std::cout << "  WARNING: stack overflow count=" << r.overflow
                      << " (safety cap hit; results may be biased)\n";
    }
    std::cout << "\nnote: DirBias-const uses constant q=0.75 (Exp003 baseline).\n";
    std::cout << "      DirBias-adjoint uses q=I[pos+1]/(I[pos-1]+I[pos+1]) clamped to ["
              << p.qClampLo << "," << p.qClampHi << "], with weight (0.5)/q right, (0.5)/(1-q) left.\n";
    std::cout << "      The adjoint-driven q adapts: moves right more where right neighbor is more important.\n";
    std::cout << "      DirBias-adjoint-approx uses the crude I=i/(L+1) to verify unbiasedness under approx importance.\n";
    std::cout << "      Expected correction for either q: q*(0.5/q)+(1-q)*(0.5/(1-q)) = 0.5+0.5 = 1, so unbiased.\n";
    return 0;
}
