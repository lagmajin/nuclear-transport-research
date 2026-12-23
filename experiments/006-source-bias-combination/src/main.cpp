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
    int srcLo = 1;   // distributed source region [srcLo..srcHi]
    int srcHi = 5;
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
    long long rrKill = 0, rrSurvive = 0, splitEvents = 0, daughters = 0, overflow = 0;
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

// sample source node from biased distribution q_i = I_i / sumI over [srcLo,srcHi], return initial weight w0=P_i/q_i
static int sampleBiasedSource(std::mt19937_64& rng, const Params& p,
                             const std::vector<double>& I, double& w0) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int lo = p.srcLo, hi = p.srcHi;
    double sumI = 0.0;
    for (int i = lo; i <= hi; ++i) sumI += I[i];
    double u = U(rng);
    double cum = 0.0;
    int src = hi;
    for (int i = lo; i <= hi; ++i) {
        cum += I[i] / sumI;
        if (u < cum) { src = i; break; }
    }
    double P = 1.0 / (hi - lo + 1);
    double q = I[src] / sumI;
    w0 = P / q;
    return src;
}

static double analogTrial(std::mt19937_64& rng, const Params& p,
                          const std::vector<double>& s, bool biasedSource,
                          const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int src;
    if (biasedSource) {
        double w0dummy;
        src = sampleBiasedSource(rng, p, I, w0dummy);
    } else {
        int lo = p.srcLo, hi = p.srcHi;
        src = lo + static_cast<int>(U(rng) * (hi - lo + 1));
        if (src > hi) src = hi;
    }
    int pos = src;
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

static double nonAnalogTrial(std::mt19937_64& rng, const Params& p,
                            const std::vector<double>& s,
                            const std::vector<double>& I, double K,
                            double cLow, double cUp, bool biasedSource,
                            bool dirBias, int dirMode, bool window,
                            Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr int CAP = 1024;
    std::array<std::pair<int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int pp, double ww) {
        if (top < CAP) stk[top++] = {pp, ww};
        else ++cnt.overflow;
    };

    int src;
    double w;
    if (biasedSource) {
        src = sampleBiasedSource(rng, p, I, w);
    } else {
        int lo = p.srcLo, hi = p.srcHi;
        src = lo + static_cast<int>(U(rng) * (hi - lo + 1));
        if (src > hi) src = hi;
        w = 1.0;
    }

    if (!window) {
        int pos = src;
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

    push(src, w);
    double score = 0.0;
    const double mL = p.cLow * K;
    const double mU = p.cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [pos, w0] = stk[--top];
        double w = w0;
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

    // distributed source reference: average T over source region
    double tSrc = 0.0;
    for (int i = p.srcLo; i <= p.srcHi; ++i) tSrc += T[i];
    tSrc /= (p.srcHi - p.srcLo + 1);

    const double kExact = T[p.srcHi]; // use rightmost source node importance for K (representative)
    // better: K = average I over source region? Use T at a representative node (srcHi) for window normalization
    // Actually K should be I at the actual sampled source; for a distributed source we use the average importance.
    double kAvg = 0.0;
    for (int i = p.srcLo; i <= p.srcHi; ++i) kAvg += T[i];
    kAvg /= (p.srcHi - p.srcLo + 1);

    std::vector<double> Ilin(p.L + 2, 0.0);
    for (int i = 1; i <= p.L; ++i) Ilin[i] = static_cast<double>(i) / (p.L + 1);
    Ilin[p.L + 1] = 1.0;
    double kLinAvg = 0.0;
    for (int i = p.srcLo; i <= p.srcHi; ++i) kLinAvg += Ilin[i];
    kLinAvg /= (p.srcHi - p.srcLo + 1);

    std::cout << "Exp006: source biasing (CADIS biased source) + direction bias + weight window\n";
    std::cout << "L=" << p.L << " source region=" << p.srcLo << ".." << p.srcHi
              << " H=" << p.histories << " cLow=" << p.cLow << " cUp=" << p.cUp
              << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "regions a: 1-5:0.05, 6-11:0.20, 12-16:0.05 (s=1-a)\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_src (avg T over source region) = " << tSrc << "\n";
    std::cout << "K_exact (avg I over source region) = " << kAvg
              << "  K_lin (avg) = " << kLinAvg << "\n\n";

    struct Def {
        std::string name;
        int kind; // 0=Analog,1=IC,2=SourceBias-exact,3=SourceBias+DirBias,4=SourceBias+DirBias+WW,5=SourceBias-approx
        std::uint64_t seed;
    };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"SourceBias-exact", 2, p.baseSeed + 3},
        {"SourceBias+DirBias", 3, p.baseSeed + 4},
        {"SourceBias+DirBias+WW", 4, p.baseSeed + 5},
        {"SourceBias-approx", 5, p.baseSeed + 6},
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
            if (d.kind == 0) sc = analogTrial(rng, p, s, false, T, cnt.collisions);
            else if (d.kind == 1) sc = nonAnalogTrial(rng, p, s, T, kAvg, p.cLow, p.cUp, false, false, 0, false, cnt);
            else if (d.kind == 2) sc = nonAnalogTrial(rng, p, s, T, kAvg, p.cLow, p.cUp, true, false, 0, false, cnt);
            else if (d.kind == 3) sc = nonAnalogTrial(rng, p, s, T, kAvg, p.cLow, p.cUp, true, true, 1, false, cnt);
            else if (d.kind == 4) sc = nonAnalogTrial(rng, p, s, T, kAvg, p.cLow, p.cUp, true, true, 1, true, cnt);
            else sc = nonAnalogTrial(rng, p, s, Ilin, kLinAvg, p.cLow, p.cUp, true, false, 0, false, cnt);
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tSrc;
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
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_src=" << tSrc
                  << " z=" << r.z << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
        if (r.overflow > 0)
            std::cout << "  WARNING: stack overflow count=" << r.overflow << "\n";
    }
    std::cout << "\nnote: Source region = nodes " << p.srcLo << ".." << p.srcHi
              << " (uniform original P_i=1/5). Biased source q_i = I_i / sumI, weight w0 = P_i/q_i.\n";
    std::cout << "      SourceBias-exact uses I=T (adjoint). SourceBias-approx uses I=i/(L+1) (crude).\n";
    std::cout << "      DirBias uses adjoint-driven q=I[pos+1]/(I[pos-1]+I[pos+1]) clamped [0.05,0.95].\n";
    std::cout << "      Source biasing + direction biasing + weight window are all importance sampling\n";
    std::cout << "      of the analog transition (survival s, direction 1/2), so all remain unbiased (B).\n";
    std::cout << "      Reference T_src = average of T_i over source region = " << tSrc << "\n";
    return 0;
}
