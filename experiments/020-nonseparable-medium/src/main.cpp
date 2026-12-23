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

// True medium (non-separable): layer absorption + a high-absorption barrier
// column at x=5 (between the source at x=4 and the right detector).
static double aLayer(int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double aTrue(int x, int y) {
    return aLayer(y) + ((x == 5) ? 0.15 : 0.0);
}
static double sTrue(int x, int y) { return 1.0 - aTrue(x, y); }
static double kappaOfS(double s) { return std::acosh(2.0 / s - 1.0); }

static std::vector<double> solveDenseTrue() {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double si = sTrue(x, y);
            A[i][i] = 1.0;
            if (x > 1) A[i][IDX(x - 1, y)] -= si / 4.0;
            if (x == GX) b[i] += si / 4.0;
            else A[i][IDX(x + 1, y)] -= si / 4.0;
            if (y > 1) A[i][IDX(x, y - 1)] -= si / 4.0;
            if (y < GY) A[i][IDX(x, y + 1)] -= si / 4.0;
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
    std::vector<std::vector<double>> vec;
};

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
        double a = aTrue(x, y);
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
        w *= sTrue(x, y);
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
        w *= sTrue(x, y);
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
    std::vector<double> T = solveDenseTrue();
    const double tRef = T[IDX(p.srcX, p.srcY)];

    // Separable surrogates for the non-separable true medium:
    //  - yavg: x-averaged survival profile
    //  - layer: layered profile ignoring the barrier column
    std::vector<double> sYavg(GY, 0.0), sLayer(GY, 0.0);
    for (int y = 1; y <= GY; ++y) {
        double sum = 0.0;
        for (int x = 1; x <= GX; ++x) sum += sTrue(x, y);
        sYavg[y - 1] = sum / GX;
        sLayer[y - 1] = 1.0 - aLayer(y);
    }
    Basis bYavg = buildBasis(sYavg);
    Basis bLayer = buildBasis(sLayer);

    std::vector<double> I_yK1 = buildField(bYavg, 1);
    std::vector<double> I_yK3 = buildField(bYavg, 3);
    std::vector<double> I_yK5 = buildField(bYavg, 5);
    std::vector<double> I_yK7 = buildField(bYavg, 7);
    std::vector<double> I_lK5 = buildField(bLayer, 5);

    const double kMid = kappaOfS(0.90);
    std::vector<double> IexpKMid(NNODES(), 0.0);
    std::vector<double> Ilin(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double d = static_cast<double>(GX + 1 - x);
            IexpKMid[IDX(x, y)] = std::exp(-kMid * d);
            Ilin[IDX(x, y)] = static_cast<double>(x) / (GX + 1);
        }
    }

    std::cout << "Exp020: separable-surrogate K-mode adjoint in a NON-separable medium\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << p.srcX << "," << p.srcY
              << ") H=" << p.histories << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "true absorption: layer a(y)=0.20/0.10 + barrier +0.15 at x=5\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << " (dense true-model reference)\n";
    std::cout << "field diagnostics vs true T:\n";
    std::cout << "| field | kappa_eff | max|I-T| | I(src) |\n";
    std::cout << "|---|---|---|---|\n";
    struct FC { std::string name; double kappa; const std::vector<double>* I; };
    std::vector<FC> fcs = {
        {"yavg-K1", bYavg.kappa[0], &I_yK1},
        {"yavg-K3", bYavg.kappa[0], &I_yK3},
        {"yavg-K5", bYavg.kappa[0], &I_yK5},
        {"yavg-K7", bYavg.kappa[0], &I_yK7},
        {"layer-K5", bLayer.kappa[0], &I_lK5},
        {"exp-kMid", kMid, &IexpKMid},
    };
    for (const FC& f : fcs) {
        std::cout << "| " << f.name << " | " << f.kappa << " | "
                  << std::scientific << std::setprecision(3) << maxFieldError(*f.I, T)
                  << std::fixed << std::setprecision(6) << " | "
                  << (*f.I)[IDX(p.srcX, p.srcY)] << " |\n";
    }
    std::cout << "\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-yavg-K1", 6, p.baseSeed + 20},
        {"DirBias-yavg-K3", 7, p.baseSeed + 21},
        {"DirBias-yavg-K5", 8, p.baseSeed + 22},
        {"DirBias-yavg-K7", 9, p.baseSeed + 23},
        {"DirBias-layer-K5", 10, p.baseSeed + 24},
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
            else if (d.kind == 6) sc = dirBiasTrial2D(rng, p, I_yK1, 1, coll);
            else if (d.kind == 7) sc = dirBiasTrial2D(rng, p, I_yK3, 1, coll);
            else if (d.kind == 8) sc = dirBiasTrial2D(rng, p, I_yK5, 1, coll);
            else if (d.kind == 9) sc = dirBiasTrial2D(rng, p, I_yK7, 1, coll);
            else sc = dirBiasTrial2D(rng, p, I_lK5, 1, coll);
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
        double fom = 0.0;
        if (mean > 0.0 && sec > 0.0) {
            fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                             : std::numeric_limits<double>::infinity();
        }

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
    std::cout << "\nnote: MC always runs on the TRUE non-separable medium (a(y)+barrier at x=5).\n";
    std::cout << "      Fields are separable surrogates built from s~(y): yavg = x-average of s,\n";
    std::cout << "      layer = ignore the barrier. K-mode fields are exact for the surrogate model\n";
    std::cout << "      but approximate for the true medium (C as fields); estimators are unbiased (B).\n";
    std::cout << "      DirBias-exact uses the true dense T -> zero variance.\n";
    return 0;
}
