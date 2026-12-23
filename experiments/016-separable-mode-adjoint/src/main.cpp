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
            if (y == 1) { /* bottom boundary score 0 */ }
            else A[i][IDX(x, y - 1)] -= si / 4.0;
            if (y == GY) { /* top boundary score 0 */ }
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

// Jacobi eigenvalue algorithm for a small symmetric matrix A (n x n).
// Returns eigenvalues lam[k] and eigenvectors vec[k][i] (k-th vector, i-th
// component), orthonormal.
static void jacobiEigen(int n,
                        std::vector<std::vector<double>> A,
                        std::vector<double>& lam,
                        std::vector<std::vector<double>>& vec) {
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += A[p][q] * A[p][q];
        if (off < 1e-28) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p][q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[p][p], aqq = A[q][q];
                double theta = (app - aqq) / (2.0 * apq);
                double t;
                if (theta >= 0.0) t = -1.0 / (theta + std::sqrt(1.0 + theta * theta));
                else t = 1.0 / (-theta + std::sqrt(1.0 + theta * theta));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    double akp = A[k][p], akq = A[k][q];
                    A[k][p] = A[p][k] = c * akp - s * akq;
                    A[k][q] = A[q][k] = s * akp + c * akq;
                }
                A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                A[p][q] = A[q][p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    lam.assign(n, 0.0);
    for (int i = 0; i < n; ++i) lam[i] = A[i][i];
    vec.assign(n, std::vector<double>(n, 0.0));
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i) vec[k][i] = V[i][k];
}

struct SepResult {
    std::vector<double> T;                    // separable exact solution (NNODES)
    std::vector<double> lam;                  // transverse eigenvalues
    std::vector<double> kappa;                // kappa_k = acosh(lam_k/2)
    std::vector<double> b;                    // b_k = <phi_k, 1>
    std::vector<std::vector<double>> vec;     // vec[k][y-1]
    int k0 = 0;                               // smallest eigenvalue index
};

// Separable spectral solver for the layered 2D adjoint.
// Multiplying the transport equation by 4/s(y) gives
//   M_y T(x,.) = T(x-1,.) + T(x+1,.),  with T(0,.)=0, T(9,.)=1,
// where M_y has diag 4/s(y), off-diagonal -1 (Dirichlet at y=0,9).
// In the eigenbasis M_y phi_k = lam_k phi_k, lam_k = 2 cosh(kappa_k), so
//   u_k(x) = b_k sinh(kappa_k x) / sinh(kappa_k (GX+1)),  b_k = <phi_k, 1>.
static SepResult separableSolve() {
    const int n = GY;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        int y = i + 1;
        M[i][i] = 4.0 / sGrid(1, y);
        if (i > 0) M[i][i - 1] = -1.0;
        if (i + 1 < n) M[i][i + 1] = -1.0;
    }
    std::vector<double> lam;
    std::vector<std::vector<double>> vec;
    jacobiEigen(n, M, lam, vec);

    int k0 = 0;
    for (int k = 1; k < n; ++k)
        if (lam[k] < lam[k0]) k0 = k;
    std::vector<double> kappa(n, 0.0), b(n, 0.0);
    for (int k = 0; k < n; ++k) {
        kappa[k] = std::acosh(lam[k] / 2.0);
        double sum = 0.0;
        for (int i = 0; i < n; ++i) sum += vec[k][i];
        b[k] = sum;
    }
    SepResult r;
    r.T.assign(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double val = 0.0;
            for (int k = 0; k < n; ++k) {
                double kk = kappa[k];
                val += vec[k][y - 1] * b[k] * std::sinh(kk * x) /
                       std::sinh(kk * (GX + 1));
            }
            r.T[IDX(x, y)] = val;
        }
    }
    r.lam = lam;
    r.kappa = kappa;
    r.b = b;
    r.vec = vec;
    r.k0 = k0;
    return r;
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

// Direction biasing (same as Exp014/015).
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

    // Dense reference (A) timed over 100 reps for a stable setup estimate.
    volatile double sink = 0.0;
    std::vector<double> T;
    auto td0 = std::chrono::steady_clock::now();
    for (int rep = 0; rep < 100; ++rep) {
        T = solve2D();
        sink += T[0];
    }
    auto td1 = std::chrono::steady_clock::now();
    const double denseSetupUs =
        std::chrono::duration<double, std::micro>(td1 - td0).count() / 100.0;
    const double tRef = T[IDX(p.srcX, p.srcY)];

    // Separable spectral solver (A) timed over 100 reps.
    SepResult sep;
    auto ts0 = std::chrono::steady_clock::now();
    for (int rep = 0; rep < 100; ++rep) {
        sep = separableSolve();
        sink += sep.T[0];
    }
    auto ts1 = std::chrono::steady_clock::now();
    const double sepSetupUs =
        std::chrono::duration<double, std::micro>(ts1 - ts0).count() / 100.0;

    if (sink < 0.0) {
        std::cout << "unexpected negative sink\n";
        return 1;
    }

    double maxDiff = 0.0;
    for (int i = 0; i < NNODES(); ++i)
        maxDiff = std::max(maxDiff, std::fabs(sep.T[i] - T[i]));

    const int k0 = sep.k0;
    const double lam0 = sep.lam[k0];
    const double kEff = sep.kappa[k0];
    const double b0 = sep.b[k0];
    const double kMid = kappaOfS(sGrid(p.srcX, p.srcY));

    // Importance fields
    std::vector<double> Iexp05(NNODES(), 0.0);
    std::vector<double> IexpKMid(NNODES(), 0.0);
    std::vector<double> IexpKEff(NNODES(), 0.0);
    std::vector<double> Imode(NNODES(), 0.0);
    std::vector<double> Ilin(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double d = static_cast<double>(GX + 1 - x);
            Iexp05[IDX(x, y)] = std::exp(-0.5 * d);
            IexpKMid[IDX(x, y)] = std::exp(-kMid * d);
            IexpKEff[IDX(x, y)] = std::exp(-kEff * d);
            double sh = std::sinh(kEff * x) / std::sinh(kEff * (GX + 1));
            Imode[IDX(x, y)] = sep.vec[k0][y - 1] * b0 * sh;
            Ilin[IDX(x, y)] = static_cast<double>(x) / (GX + 1);
        }
    }

    std::cout << "Exp016: separable spectral adjoint and principal transverse-mode closed form (2D layered)\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << p.srcX << "," << p.srcY
              << ") H=" << p.histories << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption: top/bottom rows (y<=2 or y>=7): 0.20, middle rows: 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << "\n";
    std::cout << "transverse eigenproblem (8x8): lambda_0 = " << lam0
              << " -> kappa_eff = acosh(lambda_0/2) = " << kEff
              << " (dispersion kMid = " << kMid << ")\n";
    std::cout << "phi_0(y=1..8):";
    for (int y = 1; y <= GY; ++y) std::cout << " " << sep.vec[k0][y - 1];
    std::cout << "\n";
    std::cout << "b_0=<phi_0,1> = " << b0 << "\n";
    std::cout << "separable T_sep vs dense T: max|diff| = "
              << std::scientific << std::setprecision(3) << maxDiff
              << std::fixed << std::setprecision(6)
              << ", T_sep(source) = " << sep.T[IDX(p.srcX, p.srcY)] << "\n";
    std::cout << "Imode(source) = " << Imode[IDX(p.srcX, p.srcY)]
              << ", Imode(8,4) = " << Imode[IDX(8, 4)]
              << " (T(8,4) = " << T[IDX(8, 4)] << ")\n";
    std::cout << "T(x=4,y=1..8):";
    for (int y = 1; y <= GY; ++y) std::cout << " " << T[IDX(4, y)];
    std::cout << "\nT(x=1..8,y=4):";
    for (int x = 1; x <= GX; ++x) std::cout << " " << T[IDX(x, 4)];
    std::cout << "\n";
    std::cout << "setup dense 64x64 GE = " << denseSetupUs
              << " us; separable 8x8 eigensolve + expansion = " << sepSetupUs
              << " us (avg of 100)\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-exp-k0.5", 3, p.baseSeed + 4},
        {"DirBias-exp-kMid", 4, p.baseSeed + 7},
        {"DirBias-exp-kEff", 5, p.baseSeed + 9},
        {"DirBias-exp-mode", 6, p.baseSeed + 10},
        {"DirBias-linear", 7, p.baseSeed + 5},
        {"DirBias-const-3to1", 8, p.baseSeed + 6},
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
            else if (d.kind == 4) sc = dirBiasTrial2D(rng, p, IexpKMid, 1, coll);
            else if (d.kind == 5) sc = dirBiasTrial2D(rng, p, IexpKEff, 1, coll);
            else if (d.kind == 6) sc = dirBiasTrial2D(rng, p, Imode, 1, coll);
            else if (d.kind == 7) sc = dirBiasTrial2D(rng, p, Ilin, 1, coll);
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
    std::cout << "\nnote: separable solver: M_y phi_k = lam_k phi_k (diag 4/s(y), off -1, Dirichlet y=0,9),\n";
    std::cout << "      lam_k = 2 cosh(kappa_k), T_sep = sum_k phi_k(y) b_k sinh(kappa_k x)/sinh(kappa_k (GX+1)).\n";
    std::cout << "      It is an exact (A) discrete solution; max|T_sep - T_dense| printed above.\n";
    std::cout << "      DirBias-exp-kEff uses flat-y exp(-kappa_eff (GX+1-x)) with kappa_eff = acosh(lam_0/2).\n";
    std::cout << "      DirBias-exp-mode uses the principal mode phi_0(y) b_0 sinh(kappa_eff x)/sinh(9 kappa_eff).\n";
    std::cout << "      All DirBias methods apply 0.25/q likelihood-ratio correction -> unbiased (B).\n";
    return 0;
}
