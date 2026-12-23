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

static const int GX = 8;
static const int GY = 8;

struct Params {
    int srcX = 4, srcY = 4;
    long long histories = 50000;
    std::uint64_t baseSeed = 20261223ULL;
};

struct Result {
    std::string name;
    double mean, se, bias, z;
    double collPerRoot, usPerRoot, fom;
    std::uint64_t seed;
};

static int IDX(int x, int y) { return (y - 1) * GX + (x - 1); }
static int NNODES() { return GX * GY; }

static double aGrid(int, int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double sGrid(int x, int y) { return 1.0 - aGrid(x, y); }

// Homogeneous bulk dispersion relation for an exponential field I ~ exp(k*(x)):
//   I = s/4 * (I(x-1)+I(x+1)+I(x,y-1)+I(x,y+1))  =>  cosh(k) = 2/s - 1.
static double kappaOfS(double s) { return std::acosh(2.0 / s - 1.0); }

static std::vector<double> solve2D() {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double si = sGrid(x, y);
            A[i][i] = 1.0;
            if (x == 1) { /* left boundary score 0 */ }
            else A[i][IDX(x - 1, y)] -= si / 4.0;
            if (x == GX) b[i] += si / 4.0;
            else A[i][IDX(x + 1, y)] -= si / 4.0;
            if (y == 1) { /* bottom score 0 */ }
            else A[i][IDX(x, y - 1)] -= si / 4.0;
            if (y == GY) { /* top score 0 */ }
            else A[i][IDX(x, y + 1)] -= si / 4.0;
        }
    }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < N; ++r) {
            if (std::fabs(A[r][col]) > best) { best = std::fabs(A[r][col]); piv = r; }
        }
        if (piv != col) { std::swap(A[piv], A[col]); std::swap(b[piv], b[col]); }
        if (std::fabs(A[col][col]) < 1e-15) continue;
        for (int r = col + 1; r < N; ++r) {
            double factor = A[r][col] / A[col][col];
            if (factor == 0.0) continue;
            for (int c = col; c < N; ++c) A[r][c] -= factor * A[col][c];
            b[r] -= factor * b[col];
        }
    }
    std::vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < N; ++j) sum -= A[i][j] * x[j];
        if (std::fabs(A[i][i]) > 1e-15) x[i] = sum / A[i][i];
    }
    return x;
}

static double analogTrial2D(std::mt19937_64& rng, const Params& p, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
    while (true) {
        ++coll;
        double a = aGrid(x, y);
        if (U(rng) < a) return 0.0;
        int dir = static_cast<int>(U(rng) * 4.0);
        if (dir > 3) dir = 3;
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0) return 0.0;
        if (nx == GX + 1) return 1.0;
        if (ny == 0 || ny == GY + 1) return 0.0;
        x = nx; y = ny;
    }
}

static double icTrial2D(std::mt19937_64& rng, const Params& p, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid(x, y);
        int dir = static_cast<int>(U(rng) * 4.0);
        if (dir > 3) dir = 3;
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0) return 0.0;
        if (nx == GX + 1) return w;
        if (ny == 0 || ny == GY + 1) return 0.0;
        x = nx; y = ny;
    }
}

// Direction biasing (same as Exp014).
//   dirMode 0: constant no-adjoint kernel q(L,R,D,U) = (1/6, 1/2, 1/6, 1/6).
//   dirMode 1: adjoint-driven importance sampling with interior importance I;
//              boundary importances exact (right escape = 1, losing exits = 0).
// All sampled directions corrected by 0.25/q -> unbiased (B) for any I.
static double dirBiasTrial2D(std::mt19937_64& rng, const Params& p,
                             const std::vector<double>& I, int dirMode,
                             long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid(x, y);
        int dir = 0;
        double q = 0.25;
        if (dirMode == 0) {
            double u = U(rng);
            if (u < 1.0 / 6.0)      { dir = 0; q = 1.0 / 6.0; }
            else if (u < 4.0 / 6.0) { dir = 1; q = 3.0 / 6.0; }
            else if (u < 5.0 / 6.0) { dir = 2; q = 1.0 / 6.0; }
            else                    { dir = 3; q = 1.0 / 6.0; }
        } else {
            double imp[4];
            if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
            if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
            if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
            if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
            double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
                q = 0.25;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                dir = 3;
                for (int d = 0; d < 4; ++d) {
                    cum += imp[d];
                    if (r < cum) { dir = d; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
            }
        }
        w *= 0.25 / q;
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0) return 0.0;
        if (nx == GX + 1) return w;
        if (ny == 0 || ny == GY + 1) return 0.0;
        x = nx; y = ny;
    }
}

int main() {
    Params p;

    auto ts0 = std::chrono::steady_clock::now();
    std::vector<double> T = solve2D();
    auto ts1 = std::chrono::steady_clock::now();
    const double setupExactUs =
        std::chrono::duration<double, std::micro>(ts1 - ts0).count();
    const double tRef = T[IDX(p.srcX, p.srcY)];

    const double sMid = sGrid(p.srcX, p.srcY);  // 0.9
    const double sHigh = sGrid(4, 1);           // 0.8
    const double kMid = kappaOfS(sMid);
    const double kHigh = kappaOfS(sHigh);

    std::vector<double> Iexp05(NNODES(), 0.0);
    std::vector<double> Iexp065(NNODES(), 0.0);
    std::vector<double> IexpAdapt(NNODES(), 0.0);
    std::vector<double> Ilin(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double d = static_cast<double>(GX + 1 - x);
            double ky = kappaOfS(sGrid(x, y));
            Iexp05[IDX(x, y)] = std::exp(-0.5 * d);
            Iexp065[IDX(x, y)] = std::exp(-kMid * d);
            IexpAdapt[IDX(x, y)] = std::exp(-ky * d);
            Ilin[IDX(x, y)] = static_cast<double>(x) / (GX + 1);
        }
    }

    std::cout << "Exp015: 2D layered-medium closed-form adjoint via local dispersion kappa\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << p.srcX << "," << p.srcY
              << ") H=" << p.histories << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption: top/bottom rows (y<=2 or y>=7): 0.20, middle rows: 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << "\n";
    std::cout << "kappa (cosh k = 2/s - 1): s=0.9 -> " << kMid
              << ", s=0.8 -> " << kHigh << "\n";
    std::cout << "setup time exact adjoint (64x64 dense GE): " << setupExactUs << " us\n";
    std::cout << "T(x=4,y=1..8):";
    for (int y = 1; y <= GY; ++y) std::cout << " " << T[IDX(4, y)];
    std::cout << "\nT(x=1..8,y=4):";
    for (int x = 1; x <= GX; ++x) std::cout << " " << T[IDX(x, 4)];
    std::cout << "\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-exp-k0.5", 3, p.baseSeed + 4},
        {"DirBias-exp-kMid", 4, p.baseSeed + 7},
        {"DirBias-exp-kAdaptive", 5, p.baseSeed + 8},
        {"DirBias-linear", 6, p.baseSeed + 5},
        {"DirBias-const-3to1", 7, p.baseSeed + 6},
    };

    std::vector<Result> results;
    std::cout << "| method | mean | SE | z | coll/root | us/root | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        long long coll = 0;
        double sum = 0.0, sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            double sc = 0.0;
            if (d.kind == 0) sc = analogTrial2D(rng, p, coll);
            else if (d.kind == 1) sc = icTrial2D(rng, p, coll);
            else if (d.kind == 2) sc = dirBiasTrial2D(rng, p, T, 1, coll);
            else if (d.kind == 3) sc = dirBiasTrial2D(rng, p, Iexp05, 1, coll);
            else if (d.kind == 4) sc = dirBiasTrial2D(rng, p, Iexp065, 1, coll);
            else if (d.kind == 5) sc = dirBiasTrial2D(rng, p, IexpAdapt, 1, coll);
            else if (d.kind == 6) sc = dirBiasTrial2D(rng, p, Ilin, 1, coll);
            else sc = dirBiasTrial2D(rng, p, T, 0, coll);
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
        double fom = (mean > 0.0 && se > 0.0 && sec > 0.0)
                         ? (mean * mean) / (se * se * sec) : 0.0;

        results.push_back({d.name, mean, se, bias, z, collPerRoot, usPerRoot, fom, d.seed});

        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                  << " | " << collPerRoot << " | " << usPerRoot << " | " << fom << " |\n";
    }

    std::cout << "\nchecks (finite-sample CLT, |z|<=3 OK; inf z = zero variance):\n";
    for (const Result& r : results) {
        bool ok = (r.z == std::numeric_limits<double>::infinity()) ||
                  (std::fabs(r.z) <= 3.0);
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_ref=" << tRef
                  << " se=" << r.se << " z=" << r.z << " -> "
                  << (ok ? "OK" : "CHECK FAILED") << "\n";
    }
    std::cout << "\nnote: all DirBias methods apply the 0.25/q likelihood-ratio correction -> unbiased (B).\n";
    std::cout << "      kappa comes from the homogeneous bulk dispersion relation cosh(k)=2/s-1.\n";
    std::cout << "      DirBias-exp-k0.5 is the Exp014 ad-hoc baseline; exp-kMid uses a single kappa from s=0.9;\n";
    std::cout << "      exp-kAdaptive uses kappa(y)=acosh(2/s(y)-1) per layer (captures y heterogeneity).\n";
    std::cout << "      Boundary importances are exact (right=1, losing=0); only interior I is approximate.\n";
    std::cout << "      DirBias-exact is zero-variance; the other DirBias methods trade zero variance for cheap setup.\n";
    return 0;
}
