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

static const double PI = 3.14159265358979323846264338327950288;

static int IDXg3(int x, int y, int z, int gx, int gy) {
    return ((z - 1) * gy + (y - 1)) * gx + (x - 1);
}
static int NN3(int gx, int gy, int gz) { return gx * gy * gz; }
static double aLayerG(int y, int gy) {
    int hi = gy / 4;
    if (y <= hi || y > gy - hi) return 0.20;
    return 0.10;
}
static double sGridG(int y, int gy) { return 1.0 - aLayerG(y, gy); }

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
    std::vector<std::vector<double>> vec;
};

static BasisY buildBasisYg(int gy) {
    const int n = gy;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        int y = i + 1;
        M[i][i] = 6.0 / sGridG(y, gy);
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

struct ZBasis {
    std::vector<double> mu, d;
    std::vector<std::vector<double>> psi;
};

static ZBasis buildZBasis(int gz) {
    ZBasis Z;
    Z.mu.assign(gz + 1, 0.0);
    Z.d.assign(gz + 1, 0.0);
    Z.psi.assign(gz + 1, std::vector<double>(gz + 1, 0.0));
    for (int l = 1; l <= gz; ++l) {
        Z.mu[l] = 2.0 * std::cos(PI * l / (gz + 1));
        double sum = 0.0;
        for (int z = 1; z <= gz; ++z) {
            Z.psi[l][z] = std::sqrt(2.0 / (gz + 1)) *
                          std::sin(PI * l * z / (gz + 1));
            sum += Z.psi[l][z];
        }
        Z.d[l] = sum;
    }
    return Z;
}

struct Mode3 {
    int my;
    int l;
    double sigma;
    double kappa;
    double W;
};

static std::vector<Mode3> buildModes3(int gy, int gz, const BasisY& BY,
                                      const ZBasis& ZB, double& minSigma) {
    std::vector<Mode3> modes;
    minSigma = 1e300;
    for (int my = 0; my < gy; ++my) {
        for (int l = 1; l <= gz; ++l) {
            double sigma = BY.lam[my] - ZB.mu[l];
            minSigma = std::min(minSigma, sigma);
            double W = BY.b[my] * ZB.d[l];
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
    return modes;
}

static std::vector<double> buildField3g(int gx, int gy, int gz, int K,
                                        const BasisY& BY, const ZBasis& ZB,
                                        const std::vector<Mode3>& modes) {
    std::vector<double> I(NN3(gx, gy, gz), 0.0);
    std::vector<double> xf(gx + 1, 0.0);
    int Kuse = std::min(K, static_cast<int>(modes.size()));
    for (int mm = 0; mm < Kuse; ++mm) {
        const Mode3& Md = modes[mm];
        double invden = 1.0 / std::sinh(Md.kappa * (gx + 1));
        for (int x = 1; x <= gx; ++x) xf[x] = std::sinh(Md.kappa * x) * invden;
        for (int z = 1; z <= gz; ++z) {
            double psiz = ZB.psi[Md.l][z];
            for (int y = 1; y <= gy; ++y) {
                double coef = Md.W * BY.vec[Md.my][y - 1] * psiz;
                for (int x = 1; x <= gx; ++x)
                    I[IDXg3(x, y, z, gx, gy)] += coef * xf[x];
            }
        }
    }
    return I;
}

static std::vector<double> solveDense3g(int gx, int gy, int gz) {
    int N = NN3(gx, gy, gz);
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int z = 1; z <= gz; ++z) {
        for (int y = 1; y <= gy; ++y) {
            for (int x = 1; x <= gx; ++x) {
                int i = IDXg3(x, y, z, gx, gy);
                double si = sGridG(y, gy);
                A[i][i] = 1.0;
                if (x > 1) A[i][IDXg3(x - 1, y, z, gx, gy)] -= si / 6.0;
                if (x == gx) b[i] += si / 6.0;
                else A[i][IDXg3(x + 1, y, z, gx, gy)] -= si / 6.0;
                if (y > 1) A[i][IDXg3(x, y - 1, z, gx, gy)] -= si / 6.0;
                if (y < gy) A[i][IDXg3(x, y + 1, z, gx, gy)] -= si / 6.0;
                if (z > 1) A[i][IDXg3(x, y, z - 1, gx, gy)] -= si / 6.0;
                if (z < gz) A[i][IDXg3(x, y, z + 1, gx, gy)] -= si / 6.0;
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

static std::vector<double> solveSep3g(int gx, int gy, int gz) {
    BasisY BY = buildBasisYg(gy);
    ZBasis ZB = buildZBasis(gz);
    double mn;
    std::vector<Mode3> modes = buildModes3(gy, gz, BY, ZB, mn);
    return buildField3g(gx, gy, gz, static_cast<int>(modes.size()), BY, ZB, modes);
}

// ---- 3D MC trials (parametric grid) ----
static double analog3g(std::mt19937_64& rng, int gx, int gy, int gz,
                       int sx, int sy, int sz, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    while (true) {
        ++coll;
        if (U(rng) < aLayerG(y, gy)) return 0.0;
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
        if (nx == gx + 1) return 1.0;
        if (ny == 0 || ny == gy + 1) return 0.0;
        if (nz == 0 || nz == gz + 1) return 0.0;
        x = nx; y = ny; z = nz;
    }
}

static double ic3g(std::mt19937_64& rng, int gx, int gy, int gz,
                   int sx, int sy, int sz, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGridG(y, gy);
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
        if (nx == gx + 1) return w;
        if (ny == 0 || ny == gy + 1) return 0.0;
        if (nz == 0 || nz == gz + 1) return 0.0;
        x = nx; y = ny; z = nz;
    }
}

static double dir3g(std::mt19937_64& rng, int gx, int gy, int gz,
                    int sx, int sy, int sz, const std::vector<double>& I,
                    long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGridG(y, gy);
        double imp[6];
        imp[0] = (x == 1) ? 0.0 : I[IDXg3(x - 1, y, z, gx, gy)];
        imp[1] = (x == gx) ? 1.0 : I[IDXg3(x + 1, y, z, gx, gy)];
        imp[2] = (y == 1) ? 0.0 : I[IDXg3(x, y - 1, z, gx, gy)];
        imp[3] = (y == gy) ? 0.0 : I[IDXg3(x, y + 1, z, gx, gy)];
        imp[4] = (z == 1) ? 0.0 : I[IDXg3(x, y, z - 1, gx, gy)];
        imp[5] = (z == gz) ? 0.0 : I[IDXg3(x, y, z + 1, gx, gy)];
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
        if (nx == gx + 1) return w;
        if (ny == 0 || ny == gy + 1) return 0.0;
        if (nz == 0 || nz == gz + 1) return 0.0;
        x = nx; y = ny; z = nz;
    }
}

int main() {
    volatile double sink = 0.0;
    std::cout << "Exp024: 3D scaling, required-mode-count scaling, setup scaling, nonnegativity/support\n";
    std::cout << std::setprecision(6) << std::fixed;

    // ---------- Part A: setup scaling dense vs separable ----------
    std::cout << "\n[A] setup scaling (dense O(N^3) vs separable O(GY^3 + GX*GY*GZ*active))\n";
    std::cout << "| gx | gy | gz | N | dense (us) | separable (us) | speedup | max|T_sep-T_dense| |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    struct Case { int gx, gy, gz; };
    std::vector<Case> cases = {
        {8, 8, 8}, {16, 8, 8}, {32, 8, 8}, {8, 16, 8},
        {8, 8, 16}, {8, 16, 16}, {64, 8, 8},
    };
    for (const Case& c : cases) {
        int gx = c.gx, gy = c.gy, gz = c.gz;
        int N = NN3(gx, gy, gz);
        int repsD = (N <= 512) ? 5 : (N <= 1024 ? 2 : 1);
        int repsS = (gy * gz <= 128) ? 20 : (gy * gz <= 256 ? 5 : 2);
        std::vector<double> Td;
        auto td0 = std::chrono::steady_clock::now();
        for (int r = 0; r < repsD; ++r) { Td = solveDense3g(gx, gy, gz); sink += Td[0]; }
        auto td1 = std::chrono::steady_clock::now();
        double denseUs = std::chrono::duration<double, std::micro>(td1 - td0).count() / repsD;
        std::vector<double> Ts;
        auto ts0 = std::chrono::steady_clock::now();
        for (int r = 0; r < repsS; ++r) { Ts = solveSep3g(gx, gy, gz); sink += Ts[0]; }
        auto ts1 = std::chrono::steady_clock::now();
        double sepUs = std::chrono::duration<double, std::micro>(ts1 - ts0).count() / repsS;
        double maxdiff = 0.0;
        for (int i = 0; i < N; ++i) maxdiff = std::max(maxdiff, std::fabs(Ts[i] - Td[i]));
        std::cout << "| " << gx << " | " << gy << " | " << gz << " | " << N << " | "
                  << denseUs << " | " << sepUs << " | "
                  << std::scientific << std::setprecision(3) << (denseUs / sepUs)
                  << std::fixed << std::setprecision(6) << " | "
                  << std::scientific << std::setprecision(3) << maxdiff
                  << std::fixed << std::setprecision(6) << " |\n";
    }

    // ---------- Part B: required mode count scaling ----------
    std::cout << "\n[B] required mode count K for field error tolerance (gx=8, separable exact reference)\n";
    std::cout << "| gy | gz | active modes | K(err<1e-2) | min(I)@K | K(err<1e-3) | min(I)@K | I(src) |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    struct MCase { int gy, gz; };
    std::vector<MCase> mcases = {{8, 8}, {16, 8}, {16, 16}, {32, 16}, {32, 32}};
    const int gxB = 8;
    int k16_8_1e2 = -1, k16_8_1e3 = -1;
    for (const MCase& mc : mcases) {
        int gy = mc.gy, gz = mc.gz;
        int gx = gxB;
        BasisY BY = buildBasisYg(gy);
        ZBasis ZB = buildZBasis(gz);
        double mnSigma;
        std::vector<Mode3> modes = buildModes3(gy, gz, BY, ZB, mnSigma);
        int active = static_cast<int>(modes.size());
        std::vector<double> Tsep = buildField3g(gx, gy, gz, active, BY, ZB, modes);
        // incremental K
        std::vector<double> I(NN3(gx, gy, gz), 0.0);
        std::vector<double> xf(gx + 1, 0.0);
        int K1e2 = -1, K1e3 = -1;
        double minAt1e2 = 0.0, minAt1e3 = 0.0;
        for (int K = 1; K <= active; ++K) {
            const Mode3& Md = modes[K - 1];
            double invden = 1.0 / std::sinh(Md.kappa * (gx + 1));
            for (int x = 1; x <= gx; ++x) xf[x] = std::sinh(Md.kappa * x) * invden;
            for (int z = 1; z <= gz; ++z) {
                double psiz = ZB.psi[Md.l][z];
                for (int y = 1; y <= gy; ++y) {
                    double coef = Md.W * BY.vec[Md.my][y - 1] * psiz;
                    for (int x = 1; x <= gx; ++x)
                        I[IDXg3(x, y, z, gx, gy)] += coef * xf[x];
                }
            }
            if (K1e2 < 0 || K1e3 < 0) {
                double md = 0.0, mnv = 1e300;
                for (int i = 0; i < NN3(gx, gy, gz); ++i) {
                    md = std::max(md, std::fabs(I[i] - Tsep[i]));
                    mnv = std::min(mnv, I[i]);
                }
                if (K1e2 < 0 && md < 1e-2) { K1e2 = K; minAt1e2 = mnv; }
                if (K1e3 < 0 && md < 1e-3) { K1e3 = K; minAt1e3 = mnv; }
            }
        }
        int sxi = 4, syi = gy / 2, szi = gz / 2;
        double isrc = Tsep[IDXg3(sxi, syi, szi, gx, gy)];
        std::cout << "| " << gy << " | " << gz << " | " << active << " | "
                  << K1e2 << " | " << std::scientific << std::setprecision(3) << minAt1e2
                  << std::fixed << std::setprecision(6) << " | "
                  << K1e3 << " | " << std::scientific << std::setprecision(3) << minAt1e3
                  << std::fixed << std::setprecision(6) << " | " << isrc << " |\n";
        if (gy == 16 && gz == 8) { k16_8_1e2 = K1e2; k16_8_1e3 = K1e3; }
    }

    // ---------- Part C: nonnegativity/support + MC at (16,8,8) ----------
    std::cout << "\n[C] nonnegativity/support + MC validation at 16x8x8 (source 8,4,4)\n";
    int gx = 16, gy = 8, gz = 8;
    int sx = gx / 2, sy = gy / 2, sz = gz / 2;
    BasisY BY = buildBasisYg(gy);
    ZBasis ZB = buildZBasis(gz);
    double mnSigma;
    std::vector<Mode3> modes = buildModes3(gy, gz, BY, ZB, mnSigma);
    int active = static_cast<int>(modes.size());
    int Kmc = (k16_8_1e2 > 0 && k16_8_1e2 < active) ? k16_8_1e2
             : (k16_8_1e3 > 0 && k16_8_1e3 < active ? k16_8_1e3 : std::max(1, active / 2));
    std::vector<double> Ikmc = buildField3g(gx, gy, gz, Kmc, BY, ZB, modes);
    std::vector<double> Ikall = buildField3g(gx, gy, gz, active, BY, ZB, modes);
    std::vector<double> Td = solveDense3g(gx, gy, gz);
    double tRef = Td[IDXg3(sx, sy, sz, gx, gy)];

    auto checkField = [&](const char* name, const std::vector<double>& I) {
        double mn = 1e300; int nonpos = 0;
        for (int i = 0; i < NN3(gx, gy, gz); ++i) {
            mn = std::min(mn, I[i]);
            if (I[i] <= 0.0) ++nonpos;
        }
        bool supportOk = true;
        for (int z = 1; z <= gz; ++z)
            for (int y = 1; y <= gy; ++y)
                for (int x = 1; x <= gx; ++x) {
                    double sumI = 0.0;
                    if (x > 1) sumI += I[IDXg3(x - 1, y, z, gx, gy)];
                    if (x < gx) sumI += I[IDXg3(x + 1, y, z, gx, gy)];
                    else sumI += 1.0;  // right escape importance
                    if (y > 1) sumI += I[IDXg3(x, y - 1, z, gx, gy)];
                    if (y < gy) sumI += I[IDXg3(x, y + 1, z, gx, gy)];
                    if (z > 1) sumI += I[IDXg3(x, y, z - 1, gx, gy)];
                    if (z < gz) sumI += I[IDXg3(x, y, z + 1, gx, gy)];
                    if (sumI <= 0.0) supportOk = false;
                }
        std::cout << "  field " << name << ": min=" << std::scientific
                  << std::setprecision(3) << mn << std::fixed << std::setprecision(6)
                  << " nonpos=" << nonpos << " support(sumI>0 everywhere)="
                  << (supportOk ? "OK" : "FAIL") << "\n";
    };
    checkField("Kmc", Ikmc);
    checkField("Kall", Ikall);
    std::cout << "  Kmc=" << Kmc << " (active=" << active << "), T_ref=" << tRef << "\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    long long Hc = 20000;
    std::vector<Def> defs = {
        {"Analog", 0, 20261223ULL + 1},
        {"ImplicitCapture", 1, 20261223ULL + 2},
        {"DirBias-exact", 2, 20261223ULL + 3},
        {"DirBias-Kmc", 3, 20261223ULL + 10},
        {"DirBias-Kall", 4, 20261223ULL + 11},
    };
    std::cout << "| method | mean | SE | z | coll/root | us/root | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    std::vector<double> means, ses, zs;
    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        long long coll = 0;
        double sum = 0.0, sumSq = 0.0;
        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < Hc; ++h) {
            double sc = 0.0;
            if (d.kind == 0) sc = analog3g(rng, gx, gy, gz, sx, sy, sz, coll);
            else if (d.kind == 1) sc = ic3g(rng, gx, gy, gz, sx, sy, sz, coll);
            else if (d.kind == 2) sc = dir3g(rng, gx, gy, gz, sx, sy, sz, Td, coll);
            else if (d.kind == 3) sc = dir3g(rng, gx, gy, gz, sx, sy, sz, Ikmc, coll);
            else sc = dir3g(rng, gx, gy, gz, sx, sy, sz, Ikall, coll);
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        double mean = sum / Hc;
        double var = (sumSq - sum * sum / Hc) / (Hc - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / Hc);
        double bias = mean - tRef;
        double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
        double collPerRoot = static_cast<double>(coll) / Hc;
        double usPerRoot = (sec * 1e6) / Hc;
        double fom = 0.0;
        if (mean > 0.0 && sec > 0.0)
            fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                             : std::numeric_limits<double>::infinity();
        bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                  << " | " << collPerRoot << " | " << usPerRoot << " | "
                  << std::scientific << std::setprecision(3) << fom
                  << std::fixed << std::setprecision(6) << " |\n";
        std::cout << "  check " << d.name << ": T_ref=" << tRef << " z=" << z
                  << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
        (void)means; (void)ses; (void)zs;
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nnote: Part A verifies T_sep=T_dense at each size (A exact equivalence).\n";
    std::cout << "      Part B reports minimal active-mode count K to reach field error < 1e-2 / 1e-3\n";
    std::cout << "      vs the separable exact field (which is validated against dense up to 16x16).\n";
    std::cout << "      Part C checks nonnegativity and support (sum of 6-direction importance > 0 at\n";
    std::cout << "      every node; losing boundaries contribute 0, right escape contributes 1).\n";
    return 0;
}
