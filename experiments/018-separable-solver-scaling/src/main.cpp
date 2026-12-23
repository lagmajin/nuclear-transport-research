#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <string>
#include <chrono>
#include <algorithm>

// Parametric layered 2D model:
//   GX x GY grid, absorption a(y): outer GY/4 rows 0.20, middle rows 0.10.
//   Source at (GX/2, GY/2), right boundary score 1, other boundaries 0.
// The transport operator separates: multiplying by 4/s(y) gives
//   M_y T(x,.) = T(x-1,.) + T(x+1,.),  T(0,.)=0, T(GX+1,.)=1,
// with M_y = diag(4/s(y)), off-diagonal -1 (Dirichlet at y=0, GY+1).

static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

static double aGridG(int y, int gy) {
    int hi = gy / 4;
    if (y <= hi || y > gy - hi) return 0.20;
    return 0.10;
}
static double sGridG(int y, int gy) { return 1.0 - aGridG(y, gy); }

static std::vector<double> solveDense(int gx, int gy) {
    int N = gx * gy;
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= gy; ++y) {
        for (int x = 1; x <= gx; ++x) {
            int i = IDXg(x, y, gx);
            double si = sGridG(y, gy);
            A[i][i] = 1.0;
            if (x > 1) A[i][IDXg(x - 1, y, gx)] -= si / 4.0;
            if (x == gx) b[i] += si / 4.0;
            else A[i][IDXg(x + 1, y, gx)] -= si / 4.0;
            if (y > 1) A[i][IDXg(x, y - 1, gx)] -= si / 4.0;
            if (y < gy) A[i][IDXg(x, y + 1, gx)] -= si / 4.0;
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

static std::vector<double> solveSeparable(int gx, int gy) {
    const int n = gy;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        int y = i + 1;
        M[i][i] = 4.0 / sGridG(y, gy);
        if (i > 0) M[i][i - 1] = -1.0;
        if (i + 1 < n) M[i][i + 1] = -1.0;
    }
    std::vector<double> lam;
    std::vector<std::vector<double>> vec;
    jacobiEigen(n, M, lam, vec);
    std::vector<double> kappa(n, 0.0), b(n, 0.0);
    for (int k = 0; k < n; ++k) {
        kappa[k] = std::acosh(lam[k] / 2.0);
        double sum = 0.0;
        for (int i = 0; i < n; ++i) sum += vec[k][i];
        b[k] = sum;
    }
    std::vector<double> T(gx * gy, 0.0);
    for (int y = 1; y <= gy; ++y) {
        for (int x = 1; x <= gx; ++x) {
            double val = 0.0;
            for (int k = 0; k < n; ++k) {
                double kk = kappa[k];
                val += vec[k][y - 1] * b[k] * std::sinh(kk * x) /
                       std::sinh(kk * (gx + 1));
            }
            T[IDXg(x, y, gx)] = val;
        }
    }
    return T;
}

int main() {
    volatile double sink = 0.0;

    std::cout << "Exp018: separable spectral solver setup scaling vs dense elimination\n";
    std::cout << "param layered grid: a(y)=0.20 outer GY/4 rows, 0.10 middle; src=(GX/2,GY/2)\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "| GX | GY | N | dense (us) | separable (us) | speedup | max|T_sep-T_dense| |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    struct Case { int gx, gy; };
    std::vector<Case> cases = {
        {8, 8}, {8, 16}, {8, 32}, {8, 64},
        {16, 32}, {32, 32}, {64, 8},
    };

    for (const Case& cc : cases) {
        int gx = cc.gx, gy = cc.gy;
        int N = gx * gy;

        int repsDense = (N <= 64) ? 50 : (N <= 256 ? 5 : 1);
        std::vector<double> Td;
        auto td0 = std::chrono::steady_clock::now();
        for (int r = 0; r < repsDense; ++r) {
            Td = solveDense(gx, gy);
            sink += Td[0];
        }
        auto td1 = std::chrono::steady_clock::now();
        double denseUs =
            std::chrono::duration<double, std::micro>(td1 - td0).count() / repsDense;

        int repsSep = (gy <= 16) ? 100 : (gy <= 32 ? 30 : 5);
        std::vector<double> Ts;
        auto ts0 = std::chrono::steady_clock::now();
        for (int r = 0; r < repsSep; ++r) {
            Ts = solveSeparable(gx, gy);
            sink += Ts[0];
        }
        auto ts1 = std::chrono::steady_clock::now();
        double sepUs =
            std::chrono::duration<double, std::micro>(ts1 - ts0).count() / repsSep;

        double maxDiff = 0.0;
        for (int i = 0; i < N; ++i)
            maxDiff = std::max(maxDiff, std::fabs(Ts[i] - Td[i]));

        std::cout << "| " << gx << " | " << gy << " | " << N << " | "
                  << denseUs << " | " << sepUs << " | "
                  << std::scientific << std::setprecision(3) << (denseUs / sepUs)
                  << std::fixed << std::setprecision(6) << " | "
                  << std::scientific << std::setprecision(3) << maxDiff
                  << std::fixed << std::setprecision(6) << " |\n";
    }

    if (sink < 0.0) {
        std::cout << "unexpected negative sink\n";
        return 1;
    }
    std::cout << "\nnote: dense = O((GX*GY)^3) Gaussian elimination; separable = O(GY^3) transverse\n";
    std::cout << "      eigensolve + O(GX*GY^2) modal expansion (GX-independent eigenproblem).\n";
    std::cout << "      max|T_sep - T_dense| verifies exact equivalence (A) at each size.\n";
    std::cout << "      Timing is implementation-dependent (vector allocations, sinh, Jacobi sweeps).\n";
    return 0;
}
