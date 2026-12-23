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

struct Basis {
    std::vector<double> lam, kappa, b;
    std::vector<std::vector<double>> vec;  // sorted by ascending lambda
};

// Build the transverse eigenbasis from an (approximate) survival profile sTilde(y).
static Basis buildBasis(const std::vector<double>& sTilde) {
    const int n = GY;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        M[i][i] = 4.0 / sTilde[i];
        if (i > 0) M[i][i - 1] = -1.0;
        if (i + 1 < n) M[i][i + 1] = -1.0;
    }
    std::vector<double> lam;
    std::vector<std::vector<double>> vec;
    jacobiEigen(n, M, lam, vec);
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](int a, int b) { return lam[a] < lam[b]; });

    Basis B;
    B.lam.resize(n);
    B.kappa.resize(n);
    B.b.resize(n);
    B.vec.assign(n, std::vector<double>(n, 0.0));
    for (int m = 0; m < n; ++m) {
        int k = order[m];
        B.lam[m] = lam[k];
        B.kappa[m] = std::acosh(lam[k] / 2.0);
        double sum = 0.0;
        for (int i = 0; i < n; ++i) {
            B.vec[m][i] = vec[k][i];
            sum += vec[k][i];
        }
        B.b[m] = sum;
    }
    return B;
}

static std::vector<double> buildField(const Basis& B, int K) {
    std::vector<double> I(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double val = 0.0;
            for (int m = 0; m < K; ++m) {
                double kk = B.kappa[m];
                val += B.vec[m][y - 1] * B.b[m] * std::sinh(kk * x) /
                       std::sinh(kk * (GX + 1));
            }
            I[IDX(x, y)] = val;
        }
    }
    return I;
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

static double maxFieldError(const std::vector<double>& I,
                            const std::vector<double>& T) {
    double md = 0.0;
    for (int i = 0; i < NNODES(); ++i)
        md = std::max(md, std::fabs(I[i] - T[i]));
    return md;
}

int main() {
    Params p;
    std::vector<double> T = solve2D();
    const double tRef = T[IDX(p.srcX, p.srcY)];

    // True survival profile and approximate profiles.
    std::vector<double> sTrue(GY), sHomog(GY), sPlus(GY), sMinus(GY);
    for (int y = 1; y <= GY; ++y) {
        double s = sGrid(1, y);
        sTrue[y - 1] = s;
        sHomog[y - 1] = 0.90;             // homogenized (ignore high-absorption layers)
        sPlus[y - 1] = s - 0.05;          // a + 0.05 (more absorbing)
        sMinus[y - 1] = s + 0.05;         // a - 0.05 (less absorbing)
    }

    Basis bTrue = buildBasis(sTrue);
    Basis bHomog = buildBasis(sHomog);
    Basis bPlus = buildBasis(sPlus);
    Basis bMinus = buildBasis(sMinus);

    std::cout << "Exp019: robustness of K-mode closed-form adjoint to an approximate/perturbed eigenbasis\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << p.srcX << "," << p.srcY
              << ") H=" << p.histories << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption (true): top/bottom rows 0.20, middle 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << "\n";
    std::cout << "basis diagnostics (kappa_eff = acosh(lam_0/2), field errors vs true T):\n";
    std::cout << "| basis | kappa_eff | K=1 err | K=5 err | K=7 err | I5(src) | I7(src) |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    struct BasisCase { std::string name; Basis* B; };
    std::vector<BasisCase> bcs = {
        {"true", &bTrue}, {"homog(s=0.9)", &bHomog},
        {"a+0.05", &bPlus}, {"a-0.05", &bMinus},
    };
    for (const BasisCase& bc : bcs) {
        const Basis& B = *bc.B;
        std::vector<double> f1 = buildField(B, 1);
        std::vector<double> f5 = buildField(B, 5);
        std::vector<double> f7 = buildField(B, 7);
        std::cout << "| " << bc.name << " | " << B.kappa[0] << " | "
                  << std::scientific << std::setprecision(3) << maxFieldError(f1, T)
                  << " | " << maxFieldError(f5, T) << " | " << maxFieldError(f7, T)
                  << std::fixed << std::setprecision(6) << " | "
                  << f5[IDX(p.srcX, p.srcY)] << " | " << f7[IDX(p.srcX, p.srcY)] << " |\n";
    }
    std::cout << "\n";

    // Fields for the methods.
    std::vector<double> I_trueK5 = buildField(bTrue, 5);
    std::vector<double> I_homogK1 = buildField(bHomog, 1);
    std::vector<double> I_homogK5 = buildField(bHomog, 5);
    std::vector<double> I_homogK7 = buildField(bHomog, 7);
    std::vector<double> I_plusK5 = buildField(bPlus, 5);
    std::vector<double> I_minusK5 = buildField(bMinus, 5);

    const double kMid = kappaOfS(sGrid(p.srcX, p.srcY));
    std::vector<double> IexpKMid(NNODES(), 0.0);
    std::vector<double> Ilin(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double d = static_cast<double>(GX + 1 - x);
            IexpKMid[IDX(x, y)] = std::exp(-kMid * d);
            Ilin[IDX(x, y)] = static_cast<double>(x) / (GX + 1);
        }
    }

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-true-K5", 6, p.baseSeed + 13},
        {"DirBias-homog-K1", 7, p.baseSeed + 20},
        {"DirBias-homog-K5", 8, p.baseSeed + 21},
        {"DirBias-homog-K7", 9, p.baseSeed + 22},
        {"DirBias-a+0.05-K5", 10, p.baseSeed + 23},
        {"DirBias-a-0.05-K5", 11, p.baseSeed + 24},
        {"DirBias-exp-kMid", 3, p.baseSeed + 7},
        {"DirBias-linear", 4, p.baseSeed + 5},
        {"DirBias-const-3to1", 5, p.baseSeed + 6},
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
            else if (d.kind == 3) sc = dirBiasTrial2D(rng, p, IexpKMid, 1, coll);
            else if (d.kind == 4) sc = dirBiasTrial2D(rng, p, Ilin, 1, coll);
            else if (d.kind == 5) sc = dirBiasTrial2D(rng, p, T, 0, coll);
            else if (d.kind == 6) sc = dirBiasTrial2D(rng, p, I_trueK5, 1, coll);
            else if (d.kind == 7) sc = dirBiasTrial2D(rng, p, I_homogK1, 1, coll);
            else if (d.kind == 8) sc = dirBiasTrial2D(rng, p, I_homogK5, 1, coll);
            else if (d.kind == 9) sc = dirBiasTrial2D(rng, p, I_homogK7, 1, coll);
            else if (d.kind == 10) sc = dirBiasTrial2D(rng, p, I_plusK5, 1, coll);
            else sc = dirBiasTrial2D(rng, p, I_minusK5, 1, coll);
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
    std::cout << "\nnote: MC always runs on the TRUE model; only the importance-field basis is\n";
    std::cout << "      built from an approximate s~(y) (homog: all 0.9; +-: a +-0.05).\n";
    std::cout << "      K-mode field of a wrong basis is the exact solution of the wrong model,\n";
    std::cout << "      so it is an approximation (C as a field) but the estimator is unbiased (B).\n";
    std::cout << "      All DirBias methods apply the 0.25/q likelihood-ratio correction.\n";
    return 0;
}
