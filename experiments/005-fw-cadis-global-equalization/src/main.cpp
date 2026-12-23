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
    std::uint64_t baseSeed = 20261223ULL;
};

struct RunStats {
    double sumR = 0, sumSqR = 0;
    double sumL = 0, sumSqL = 0;
    long long collisions = 0;
    long long rrKill = 0, rrSurvive = 0, splitEvents = 0, daughters = 0, overflow = 0;
};

struct Result {
    std::string name;
    double meanR, seR, zR;
    double meanL, seL, zL;
    double relR, relL, unif;
    double collPerRoot, usPerRoot, fomR, fomL;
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

static std::vector<double> solveTridiag(const std::vector<double>& s, int L,
                                       const std::vector<double>& rhs) {
    const int n = L;
    std::vector<double> diag(n, 1.0), lower(n, 0.0), upper(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double si = s[i + 1];
        lower[i] = -si / 2.0;
        upper[i] = -si / 2.0;
    }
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
    return x;
}

// adjoint for right escape: detector at right boundary
static std::vector<double> solveRight(const std::vector<double>& s, int L) {
    std::vector<double> rhs(L, 0.0);
    rhs[L - 1] = s[L] / 2.0;
    std::vector<double> x = solveTridiag(s, L, rhs);
    std::vector<double> T(L + 2, 0.0);
    T[0] = 0.0;
    for (int i = 1; i <= L; ++i) T[i] = x[i - 1];
    T[L + 1] = 1.0;
    return T;
}

// adjoint for left escape: detector at left boundary
static std::vector<double> solveLeft(const std::vector<double>& s, int L) {
    std::vector<double> rhs(L, 0.0);
    rhs[0] = s[1] / 2.0;
    std::vector<double> x = solveTridiag(s, L, rhs);
    std::vector<double> R(L + 2, 0.0);
    R[0] = 1.0;
    for (int i = 1; i <= L; ++i) R[i] = x[i - 1];
    R[L + 1] = 0.0;
    return R;
}

// forward flux from source
static std::vector<double> solveForward(const std::vector<double>& s, int L, int src) {
    std::vector<double> rhs(L, 0.0);
    rhs[src - 1] = 1.0;
    std::vector<double> x = solveTridiag(s, L, rhs);
    std::vector<double> phi(L + 2, 0.0);
    phi[0] = 0.0;
    for (int i = 1; i <= L; ++i) phi[i] = x[i - 1];
    phi[L + 1] = 0.0;
    return phi;
}

// FW-smooth: adjoint with distributed source q_i = 1/phi_i (global response, forward-weighted)
static std::vector<double> solveFwSmooth(const std::vector<double>& s, int L,
                                         const std::vector<double>& phi) {
    std::vector<double> rhs(L, 0.0);
    for (int i = 1; i <= L; ++i) rhs[i - 1] = 1.0 / phi[i];
    std::vector<double> x = solveTridiag(s, L, rhs);
    std::vector<double> psi(L + 2, 0.0);
    psi[0] = 0.0;
    for (int i = 1; i <= L; ++i) psi[i] = x[i - 1];
    psi[L + 1] = 0.0;
    return psi;
}

static std::pair<double, double> analogTrial(std::mt19937_64& rng, const Params& p,
                                             const std::vector<double>& s, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int pos = p.source;
    while (true) {
        ++coll;
        double absorb = 1.0 - s[pos];
        if (U(rng) < absorb) return {0.0, 0.0};
        int d = (U(rng) < 0.5) ? -1 : +1;
        int np = pos + d;
        if (np == 0) return {0.0, 1.0};
        if (np == p.L + 1) return {1.0, 0.0};
        pos = np;
    }
}

// windowed trial; returns (rightScore, leftScore). I is the importance vector, K=I[source].
static std::pair<double, double> wwTrial(std::mt19937_64& rng, const Params& p,
                                         const std::vector<double>& s,
                                         const std::vector<double>& I, double K,
                                         double cLow, double cUp, RunStats& st) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr int CAP = 1024;
    std::array<std::pair<int, double>, CAP> stack;
    int top = 0;
    auto push = [&](int pp, double ww) {
        if (top < CAP) stack[top++] = {pp, ww};
        else ++st.overflow;
    };
    push(p.source, 1.0);
    double rightScore = 0.0, leftScore = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [pos, w] = stack[--top];
        bool alive = true;
        while (alive) {
            ++st.collisions;
            w *= s[pos];
            int d = (U(rng) < 0.5) ? -1 : +1;
            int np = pos + d;
            if (np == 0) {
                leftScore += w;
                alive = false;
                break;
            }
            if (np == p.L + 1) {
                rightScore += w;
                alive = false;
                break;
            }
            pos = np;
            double m = w * I[pos];
            if (m < mL) {
                double pSurvive = m / mS;
                if (U(rng) < pSurvive) {
                    w = mS / I[pos];
                    ++st.rrSurvive;
                } else {
                    ++st.rrKill;
                    alive = false;
                    break;
                }
            } else if (m > mU) {
                int n = static_cast<int>(std::ceil(m / mU));
                if (n < 2) n = 2;
                double wd = w / n;
                for (int k = 0; k < n; ++k) {
                    if (top < CAP) stack[top++] = {pos, wd};
                    else ++st.overflow;
                }
                ++st.splitEvents;
                st.daughters += n;
                alive = false;
                break;
            }
        }
    }
    return {rightScore, leftScore};
}

static std::pair<double, double> icTrial(std::mt19937_64& rng, const Params& p,
                                         const std::vector<double>& s, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int pos = p.source;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= s[pos];
        int d = (U(rng) < 0.5) ? -1 : +1;
        int np = pos + d;
        if (np == 0) return {0.0, w};
        if (np == p.L + 1) return {w, 0.0};
        pos = np;
    }
}

int main() {
    Params p;
    std::vector<double> s = buildSurvival(p.L);
    std::vector<double> T = solveRight(s, p.L);   // right-detector adjoint
    std::vector<double> R = solveLeft(s, p.L);    // left-detector adjoint
    std::vector<double> Phi = solveForward(s, p.L, p.source);
    std::vector<double> Psi = solveFwSmooth(s, p.L, Phi); // FW: adjoint with source 1/Phi

    const double tRef = T[p.source];
    const double rRef = R[p.source];

    std::vector<double> IcadisR = T;
    std::vector<double> IcadisL = R;
    std::vector<double> Inaive(p.L + 2, 0.0);
    for (int i = 1; i <= p.L; ++i) Inaive[i] = (T[i] + R[i]) / 2.0;
    Inaive[0] = 0.0; Inaive[p.L + 1] = 0.0;
    std::vector<double> Ifw = Psi;

    const double kCadisR = IcadisR[p.source];
    const double kCadisL = IcadisL[p.source];
    const double kNaive = Inaive[p.source];
    const double kFw = Ifw[p.source];

    std::cout << "Exp005: FW-CADIS global equalization - multi-tally (right & left escape)\n";
    std::cout << "L=" << p.L << " source=" << p.source << " H=" << p.histories
              << " cLow=" << p.cLow << " cUp=" << p.cUp << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "regions a: 1-5:0.05, 6-11:0.20, 12-16:0.05 (s=1-a)\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(right escape)=" << tRef << "  R_ref(left escape)=" << rRef << "\n";
    std::cout << "A_ref(absorb)=" << (1.0 - tRef - rRef) << "\n";
    std::cout << "K_CADIS_right=" << kCadisR << " K_CADIS_left=" << kCadisL
              << " K_naive=" << kNaive << " K_FWsmooth=" << kFw << "\n";
    std::cout << "Phi[source]=" << Phi[p.source] << " Phi[node16]=" << Phi[16] << "\n\n";

    struct Def {
        std::string name;
        int kind; // 0=Analog,1=IC,2=WW-CADIS-right,3=WW-CADIS-left,4=WW-naive-global,5=WW-FW-smooth
        std::uint64_t seed;
    };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"WW-CADIS-right", 2, p.baseSeed + 3},
        {"WW-CADIS-left", 3, p.baseSeed + 4},
        {"WW-naive-global", 4, p.baseSeed + 5},
        {"WW-FW-smooth", 5, p.baseSeed + 6},
    };

    std::vector<Result> results;
    std::cout << "=== Right-tally (transmission) ===\n";
    std::cout << "| method | meanR | SE_R | z_R | FOM_R |\n";
    std::cout << "|---|---|---|---|---|\n";
    std::cout << "=== Left-tally (reflection) ===\n";
    std::cout << "| method | meanL | SE_L | z_L | FOM_L |\n";
    std::cout << "|---|---|---|---|---|\n";
    std::cout << "=== Uniformity summary ===\n";
    std::cout << "| method | relErr_R | relErr_L | unif(relR/relL) | coll/root | rrKill | rrSurv | splitEv | daug/root | us/root |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        RunStats st;
        double sumR = 0, sumSqR = 0, sumL = 0, sumSqL = 0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            std::pair<double, double> sc = {0.0, 0.0};
            if (d.kind == 0) {
                auto pr = analogTrial(rng, p, s, st.collisions);
                sc = pr;
            } else if (d.kind == 1) {
                long long c = 0;
                auto pr = icTrial(rng, p, s, c);
                st.collisions += c;
                sc = pr;
            } else {
                const std::vector<double>* Iptr = nullptr;
                double K = 0;
                if (d.kind == 2) { Iptr = &IcadisR; K = kCadisR; }
                else if (d.kind == 3) { Iptr = &IcadisL; K = kCadisL; }
                else if (d.kind == 4) { Iptr = &Inaive; K = kNaive; }
                else { Iptr = &Ifw; K = kFw; }
                auto pr = wwTrial(rng, p, s, *Iptr, K, p.cLow, p.cUp, st);
                sc = pr;
            }
            sumR += sc.first;
            sumSqR += sc.first * sc.first;
            sumL += sc.second;
            sumSqL += sc.second * sc.second;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double meanR = sumR / p.histories;
        double varR = (sumSqR - sumR * sumR / p.histories) / (p.histories - 1);
        if (varR < 0) varR = 0;
        double seR = std::sqrt(varR / p.histories);
        double zR = (seR > 0) ? (meanR - tRef) / seR : std::numeric_limits<double>::infinity();
        double relR = (meanR > 0) ? seR / meanR : 0;

        double meanL = sumL / p.histories;
        double varL = (sumSqL - sumL * sumL / p.histories) / (p.histories - 1);
        if (varL < 0) varL = 0;
        double seL = std::sqrt(varL / p.histories);
        double zL = (seL > 0) ? (meanL - rRef) / seL : std::numeric_limits<double>::infinity();
        double relL = (meanL > 0) ? seL / meanL : 0;

        double unif = (relL > 0) ? (relR / relL) : 0;
        double collPerRoot = static_cast<double>(st.collisions) / p.histories;
        double usPerRoot = (sec * 1e6) / p.histories;
        double fomR = (meanR > 0 && seR > 0 && sec > 0) ? (meanR * meanR) / (seR * seR * sec) : 0;
        double fomL = (meanL > 0 && seL > 0 && sec > 0) ? (meanL * meanL) / (seL * seL * sec) : 0;
        double daugPerRoot = static_cast<double>(st.daughters) / p.histories;

        results.push_back({d.name, meanR, seR, zR, meanL, seL, zL, relR, relL, unif,
                           collPerRoot, usPerRoot, fomR, fomL, st.rrKill, st.rrSurvive,
                           st.splitEvents, daugPerRoot, st.overflow, d.seed});

        std::cout << "ROW " << d.name << " | meanR=" << meanR << " seR=" << seR << " zR=" << zR
                  << " | meanL=" << meanL << " seL=" << seL << " zL=" << zL
                  << " | relR=" << relR << " relL=" << relL << " unif=" << unif
                  << " | coll=" << collPerRoot << " rrKill=" << st.rrKill
                  << " rrSurv=" << st.rrSurvive << " split=" << st.splitEvents
                  << " daug=" << daugPerRoot << " us=" << usPerRoot
                  << " FOM_R=" << fomR << " FOM_L=" << fomL << "\n";
    }

    std::cout << "\nchecks (finite-sample CLT, |z|<=3 OK):\n";
    for (const Result& r : results) {
        bool okR = std::fabs(r.zR) <= 3.0;
        bool okL = std::fabs(r.zL) <= 3.0;
        std::cout << "- " << r.name << ": zR=" << r.zR << " (" << (okR ? "OK" : "CHECK")
                  << "), zL=" << r.zL << " (" << (okL ? "OK" : "CHECK") << ")\n";
        if (r.overflow > 0)
            std::cout << "  WARNING: stack overflow count=" << r.overflow << "\n";
    }
    std::cout << "\nnote: Right-tally = P(right escape) ~ " << tRef << " (rare, deep-penetration-ish for right).\n";
    std::cout << "      Left-tally  = P(left escape) ~ " << rRef << " (more common).\n";
    std::cout << "      WW-CADIS-right optimizes right detector (I=T); WW-CADIS-left optimizes left (I=R).\n";
    std::cout << "      WW-naive-global uses I=(T+R)/2 (global importance, no forward weighting).\n";
    std::cout << "      WW-FW-smooth uses I=adjoint solve with source 1/Phi (FW-CADIS-like, forward-weighted).\n";
    std::cout << "      Uniformity = relErr_R/relErr_L; closer to 1.0 = more uniform relative error.\n";
    std::cout << "      Each root scores both tallies (right on right-escape, left on left-escape); IC/WW suppress absorption.\n";
    return 0;
}
