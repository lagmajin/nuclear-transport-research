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
static const int GZ = 8;
static const double PI = 3.14159265358979323846264338327950288;

struct Params {
    int srcX = 4, srcY = 4, srcZ = 4;
    long long histories = 50000;
    std::uint64_t baseSeed = 20261223ULL;
};

struct Result {
    std::string name;
    double mean, se, bias, z;
    double collPerRoot, usPerRoot, fom;
    std::uint64_t seed;
};

static int IDX3(int x, int y, int z) {
    return (z - 1) * GX * GY + (y - 1) * GX + (x - 1);
}
static int NNODES3() { return GX * GY * GZ; }

static double aGrid(int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double sGrid(int y) { return 1.0 - aGrid(y); }

// Dense 3D reference: 6-direction analog kernel, T = (s(y)/6) * sum_6 V_d.
static std::vector<double> solveDense3() {
    int N = NNODES3();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int z = 1; z <= GZ; ++z) {
        for (int y = 1; y <= GY; ++y) {
            for (int x = 1; x <= GX; ++x) {
                int i = IDX3(x, y, z);
                double si = sGrid(y);
                A[i][i] = 1.0;
                if (x > 1) A[i][IDX3(x - 1, y, z)] -= si / 6.0;
                if (x == GX) b[i] += si / 6.0;
                else A[i][IDX3(x + 1, y, z)] -= si / 6.0;
                if (y > 1) A[i][IDX3(x, y - 1, z)] -= si / 6.0;
                if (y < GY) A[i][IDX3(x, y + 1, z)] -= si / 6.0;
                if (z > 1) A[i][IDX3(x, y, z - 1)] -= si / 6.0;
                if (z < GZ) A[i][IDX3(x, y, z + 1)] -= si / 6.0;
            }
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

struct BasisY {
    std::vector<double> lam, b;
    std::vector<std::vector<double>> vec;  // sorted by ascending lambda
};

static BasisY buildBasisY() {
    const int n = GY;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        int y = i + 1;
        M[i][i] = 6.0 / sGrid(y);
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
    BasisY B;
    B.lam.resize(n);
    B.b.resize(n);
    B.vec.assign(n, std::vector<double>(n, 0.0));
    for (int m = 0; m < n; ++m) {
        int k = order[m];
        B.lam[m] = lam[k];
        double sum = 0.0;
        for (int i = 0; i < n; ++i) {
            B.vec[m][i] = vec[k][i];
            sum += vec[k][i];
        }
        B.b[m] = sum;
    }
    return B;
}

struct Mode3 {
    int my;
    int l;
    double sigma;
    double kappa;
    double W;  // b_my * d_l
};

int main() {
    Params p;
    std::vector<double> T = solveDense3();
    const double tRef = T[IDX3(p.srcX, p.srcY, p.srcZ)];

    BasisY BY = buildBasisY();

    // z sine basis (Dirichlet z=0, GZ+1): psi_l(z)=sqrt(2/(GZ+1)) sin(l*pi*z/(GZ+1)),
    // eigenvalue mu_l = 2 cos(l*pi/(GZ+1)) for the z-adjacency operator.
    std::vector<double> mu(GZ + 1, 0.0), d(GZ + 1, 0.0);
    std::vector<std::vector<double>> psi(GZ + 1, std::vector<double>(GZ + 1, 0.0));
    for (int l = 1; l <= GZ; ++l) {
        mu[l] = 2.0 * std::cos(PI * l / (GZ + 1));
        double sum = 0.0;
        for (int z = 1; z <= GZ; ++z) {
            psi[l][z] = std::sqrt(2.0 / (GZ + 1)) *
                        std::sin(PI * l * z / (GZ + 1));
            sum += psi[l][z];
        }
        d[l] = sum;
    }

    // Collect active (nonzero-contribution) double modes, ordered by ascending sigma.
    std::vector<Mode3> modes;
    double minSigma = 1e300;
    for (int my = 0; my < GY; ++my) {
        for (int l = 1; l <= GZ; ++l) {
            double sigma = BY.lam[my] - mu[l];
            minSigma = std::min(minSigma, sigma);
            double W = BY.b[my] * d[l];
            if (std::fabs(W) < 1e-9) continue;
            Mode3 Md;
            Md.my = my;
            Md.l = l;
            Md.sigma = sigma;
            Md.kappa = std::acosh(sigma / 2.0);
            Md.W = W;
            modes.push_back(Md);
        }
    }
    std::sort(modes.begin(), modes.end(),
              [](const Mode3& a, const Mode3& b) { return a.sigma < b.sigma; });

    auto buildField3 = [&](int K) {
        std::vector<double> I(NNODES3(), 0.0);
        for (int z = 1; z <= GZ; ++z) {
            for (int y = 1; y <= GY; ++y) {
                for (int x = 1; x <= GX; ++x) {
                    double val = 0.0;
                    for (int mm = 0; mm < K && mm < (int)modes.size(); ++mm) {
                        const Mode3& Md = modes[mm];
                        double xf = std::sinh(Md.kappa * x) /
                                    std::sinh(Md.kappa * (GX + 1));
                        val += Md.W * BY.vec[Md.my][y - 1] * psi[Md.l][z] * xf;
                    }
                    I[IDX3(x, y, z)] = val;
                }
            }
        }
        return I;
    };

    std::vector<double> Tsep = buildField3((int)modes.size());
    double maxDiff = 0.0;
    for (int i = 0; i < NNODES3(); ++i)
        maxDiff = std::max(maxDiff, std::fabs(Tsep[i] - T[i]));

    std::cout << "Exp023: 3D layered separable spectral adjoint (double-mode: y-eigen x z-sine)\n";
    std::cout << "GX=" << GX << " GY=" << GY << " GZ=" << GZ << " src=("
              << p.srcX << "," << p.srcY << "," << p.srcZ << ") H=" << p.histories
              << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption (y layers): y<=2 or y>=7 -> 0.20, middle -> 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << "\n";
    std::cout << "6/s(y) y-eigenvalues:";
    for (int m = 0; m < GY; ++m) std::cout << " " << BY.lam[m];
    std::cout << "\nmin sigma = lambda_m - mu_l = " << minSigma << " (all > 2 -> hyperbolic)\n";
    std::cout << "active (nonzero-contribution) double modes = " << modes.size() << "\n";
    std::cout << "first modes (my, l, sigma, kappa, W):\n";
    for (int mm = 0; mm < (int)modes.size() && mm < 8; ++mm) {
        std::cout << "  " << (mm + 1) << ": my=" << (modes[mm].my + 1)
                  << " l=" << modes[mm].l << " sigma=" << modes[mm].sigma
                  << " kappa=" << modes[mm].kappa << " W=" << modes[mm].W << "\n";
    }
    std::cout << "separable T_sep vs dense T: max|diff| = "
              << std::scientific << std::setprecision(3) << maxDiff
              << std::fixed << std::setprecision(6) << "\n";
    std::cout << "truncation accuracy (K, min(I_K), I_K(src), max|I_K-T|):\n";
    int Ks[5] = {1, 2, 4, 8, 16};
    std::vector<std::vector<double>> fields;
    for (int ki = 0; ki < 5; ++ki) {
        int K = std::min(Ks[ki], (int)modes.size());
        std::vector<double> I = buildField3(K);
        fields.push_back(I);
        double mn = 1e300, mx = 0.0;
        for (int i = 0; i < NNODES3(); ++i) {
            mn = std::min(mn, I[i]);
            mx = std::max(mx, std::fabs(I[i] - T[i]));
        }
        std::cout << "  K=" << Ks[ki] << " min=" << mn
                  << " I(src)=" << I[IDX3(p.srcX, p.srcY, p.srcZ)]
                  << " maxdiff=" << std::scientific << std::setprecision(3) << mx
                  << std::fixed << std::setprecision(6) << "\n";
    }
    std::cout << "\n";

    // ---- 3D Monte Carlo trials ----
    auto analog3 = [&](std::mt19937_64& rng, long long& coll) {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int x = p.srcX, y = p.srcY, z = p.srcZ;
        while (true) {
            ++coll;
            if (U(rng) < aGrid(y)) return 0.0;
            int dir = static_cast<int>(U(rng) * 6.0);
            if (dir > 5) dir = 5;
            int nx = x, ny = y, nz = z;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else if (dir == 3) ny = y + 1;
            else if (dir == 4) nz = z - 1;
            else nz = z + 1;
            if (nx == 0) return 0.0;
            if (nx == GX + 1) return 1.0;
            if (ny == 0 || ny == GY + 1) return 0.0;
            if (nz == 0 || nz == GZ + 1) return 0.0;
            x = nx; y = ny; z = nz;
        }
    };
    auto ic3 = [&](std::mt19937_64& rng, long long& coll) {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int x = p.srcX, y = p.srcY, z = p.srcZ;
        double w = 1.0;
        while (true) {
            ++coll;
            w *= sGrid(y);
            int dir = static_cast<int>(U(rng) * 6.0);
            if (dir > 5) dir = 5;
            int nx = x, ny = y, nz = z;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else if (dir == 3) ny = y + 1;
            else if (dir == 4) nz = z - 1;
            else nz = z + 1;
            if (nx == 0) return 0.0;
            if (nx == GX + 1) return w;
            if (ny == 0 || ny == GY + 1) return 0.0;
            if (nz == 0 || nz == GZ + 1) return 0.0;
            x = nx; y = ny; z = nz;
        }
    };
    auto dir3 = [&](std::mt19937_64& rng, const std::vector<double>& I,
                    long long& coll) {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int x = p.srcX, y = p.srcY, z = p.srcZ;
        double w = 1.0;
        while (true) {
            ++coll;
            w *= sGrid(y);
            double imp[6];
            imp[0] = (x == 1) ? 0.0 : I[IDX3(x - 1, y, z)];
            imp[1] = (x == GX) ? 1.0 : I[IDX3(x + 1, y, z)];
            imp[2] = (y == 1) ? 0.0 : I[IDX3(x, y - 1, z)];
            imp[3] = (y == GY) ? 0.0 : I[IDX3(x, y + 1, z)];
            imp[4] = (z == 1) ? 0.0 : I[IDX3(x, y, z - 1)];
            imp[5] = (z == GZ) ? 0.0 : I[IDX3(x, y, z + 1)];
            double sumI = 0.0;
            for (int dd = 0; dd < 6; ++dd) {
                if (imp[dd] < 0.0) imp[dd] = 0.0;
                sumI += imp[dd];
            }
            int dir = 5;
            double q = 1.0 / 6.0;
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * 6.0);
                if (dir > 5) dir = 5;
                q = 1.0 / 6.0;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                for (int dd = 0; dd < 6; ++dd) {
                    cum += imp[dd];
                    if (r < cum) { dir = dd; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
            }
            w *= (1.0 / 6.0) / q;
            int nx = x, ny = y, nz = z;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else if (dir == 3) ny = y + 1;
            else if (dir == 4) nz = z - 1;
            else nz = z + 1;
            if (nx == 0) return 0.0;
            if (nx == GX + 1) return w;
            if (ny == 0 || ny == GY + 1) return 0.0;
            if (nz == 0 || nz == GZ + 1) return 0.0;
            x = nx; y = ny; z = nz;
        }
    };

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"DirBias-exact", 2, p.baseSeed + 3},
        {"DirBias-mode-K1", 3, p.baseSeed + 10},
        {"DirBias-mode-K2", 4, p.baseSeed + 11},
        {"DirBias-mode-K4", 5, p.baseSeed + 12},
        {"DirBias-mode-K8", 6, p.baseSeed + 13},
        {"DirBias-mode-K16", 7, p.baseSeed + 14},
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
            if (d.kind == 0) sc = analog3(rng, coll);
            else if (d.kind == 1) sc = ic3(rng, coll);
            else if (d.kind == 2) sc = dir3(rng, T, coll);
            else {
                int idx = d.kind - 3;  // 0..4 -> K1,K2,K4,K8,K16
                sc = dir3(rng, fields[idx], coll);
            }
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
    std::cout << "\nnote: 3D transport T=(s/6)*sum_6 V; multiplying by 6/s(y) gives\n";
    std::cout << "      M_y T = T(x+-1)+T(z+-1), M_y=diag(6/s(y))-y-adj (Dirichlet y=0,9).\n";
    std::cout << "      z is diagonalized by sine modes (Dirichlet z=0,9); sigma=lambda_m-mu_l>2\n";
    std::cout << "      for all modes, so x is hyperbolic sinh with kappa=acosh(sigma/2).\n";
    std::cout << "      T_sep = sum_{m,l} phi_m(y) psi_l(z) b_m d_l sinh(kappa x)/sinh(kappa 9).\n";
    std::cout << "      K-mode fields use the first K active modes ordered by ascending sigma.\n";
    std::cout << "      DirBias: q_d ~ imp[d]/sum with (1/6)/q correction -> unbiased (B).\n";
    return 0;
}
