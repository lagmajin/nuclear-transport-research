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
static const double SQRT1_2 = 0.70710678118654752440;

// ===================== 2D helpers =====================
static int IDX(int x, int y) { return (y - 1) * GX + (x - 1); }
static int NNODES() { return GX * GY; }
static double aLayer(int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
struct Model2 {
    std::vector<int> bx;
    double b = 0.0;
    double a(int x, int y) const {
        double aa = aLayer(y);
        for (int xx : bx) if (x == xx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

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
static Basis buildBasis(const std::vector<double>& sY) {
    const int n = GY;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        M[i][i] = 4.0 / sY[i];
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
static std::vector<double> solveDense2(const Model2& m) {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double si = m.s(x, y);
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
static void applyK2(const std::vector<double>& f, const Model2& m,
                    std::vector<double>& out) {
    for (int y = 1; y <= GY; ++y)
        for (int x = 1; x <= GX; ++x) {
            double sum = 0.0;
            if (x > 1) sum += f[IDX(x - 1, y)];
            if (x < GX) sum += f[IDX(x + 1, y)];
            if (y > 1) sum += f[IDX(x, y - 1)];
            if (y < GY) sum += f[IDX(x, y + 1)];
            out[IDX(x, y)] = (m.s(x, y) / 4.0) * sum;
        }
}
static void residual2(const std::vector<double>& f, const Model2& m,
                      std::vector<double>& R) {
    R.assign(NNODES(), 0.0);
    applyK2(f, m, R);
    for (int y = 1; y <= GY; ++y)
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double bi = (x == GX) ? (m.s(x, y) / 4.0) : 0.0;
            R[i] = f[i] - R[i] - bi;
        }
}
static void haar1D_fwd(std::vector<double>& a) {
    int n = static_cast<int>(a.size());
    for (int len = n; len >= 2; len >>= 1)
        for (int i = 0; i < len / 2; ++i) {
            double u = a[i], v = a[i + len / 2];
            a[i] = (u + v) * SQRT1_2;
            a[i + len / 2] = (u - v) * SQRT1_2;
        }
}
static void haar1D_inv(std::vector<double>& a) {
    int n = static_cast<int>(a.size());
    for (int len = 2; len <= n; len <<= 1)
        for (int i = 0; i < len / 2; ++i) {
            double c = a[i], dd = a[i + len / 2];
            a[i] = (c + dd) * SQRT1_2;
            a[i + len / 2] = (c - dd) * SQRT1_2;
        }
}
static void haar2D_fwd(std::vector<double>& d, int gx, int gy) {
    std::vector<double> tmp;
    for (int y = 0; y < gy; ++y) {
        tmp.assign(gx, 0.0);
        for (int x = 0; x < gx; ++x) tmp[x] = d[y * gx + x];
        haar1D_fwd(tmp);
        for (int x = 0; x < gx; ++x) d[y * gx + x] = tmp[x];
    }
    for (int x = 0; x < gx; ++x) {
        tmp.assign(gy, 0.0);
        for (int y = 0; y < gy; ++y) tmp[y] = d[y * gx + x];
        haar1D_fwd(tmp);
        for (int y = 0; y < gy; ++y) d[y * gx + x] = tmp[y];
    }
}
static void haar2D_inv(std::vector<double>& d, int gx, int gy) {
    std::vector<double> tmp;
    for (int x = 0; x < gx; ++x) {
        tmp.assign(gy, 0.0);
        for (int y = 0; y < gy; ++y) tmp[y] = d[y * gx + x];
        haar1D_inv(tmp);
        for (int y = 0; y < gy; ++y) d[y * gx + x] = tmp[y];
    }
    for (int y = 0; y < gy; ++y) {
        tmp.assign(gx, 0.0);
        for (int x = 0; x < gx; ++x) tmp[x] = d[y * gx + x];
        haar1D_inv(tmp);
        for (int x = 0; x < gx; ++x) d[y * gx + x] = tmp[x];
    }
}
static std::vector<double> compressHaar(const std::vector<double>& R, int keepK) {
    int N = NNODES();
    std::vector<double> c = R;
    haar2D_fwd(c, GX, GY);
    std::vector<int> idx(N);
    for (int i = 0; i < N; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(),
              [&](int a, int b) { return std::fabs(c[a]) > std::fabs(c[b]); });
    std::vector<double> out(N, 0.0);
    int kk = std::min(keepK, N);
    for (int j = 0; j < kk; ++j) out[idx[j]] = c[idx[j]];
    haar2D_inv(out, GX, GY);
    return out;
}
static int haarKForEnergy(const std::vector<double>& R, double frac) {
    int N = NNODES();
    std::vector<double> c = R;
    haar2D_fwd(c, GX, GY);
    double total = 0.0;
    for (int i = 0; i < N; ++i) total += c[i] * c[i];
    std::vector<double> mag(N);
    for (int i = 0; i < N; ++i) mag[i] = std::fabs(c[i]);
    std::sort(mag.begin(), mag.end(), std::greater<double>());
    double cum = 0.0;
    for (int k = 1; k <= N; ++k) {
        cum += mag[k - 1] * mag[k - 1];
        if (cum >= frac * total) return k;
    }
    return N;
}
static double maxField2(const std::vector<double>& I) {
    double mx = 0.0;
    for (double v : I) mx = std::max(mx, v);
    return mx;
}

static double analog2(std::mt19937_64& rng, const Model2& m,
                      int x0, int y0, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    while (true) {
        ++coll;
        if (U(rng) < m.a(x, y)) return 0.0;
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
static double ic2(std::mt19937_64& rng, const Model2& m,
                  int x0, int y0, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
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
static double dir2(std::mt19937_64& rng, const Model2& m,
                   int x0, int y0, const std::vector<double>& I,
                   int dirMode, double floorVal, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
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
            bool interior[4];
            if (x == 1) { imp[0] = 0.0; interior[0] = false; }
            else { imp[0] = I[IDX(x - 1, y)]; interior[0] = true; }
            if (x == GX) { imp[1] = 1.0; interior[1] = false; }
            else { imp[1] = I[IDX(x + 1, y)]; interior[1] = true; }
            if (y == 1) { imp[2] = 0.0; interior[2] = false; }
            else { imp[2] = I[IDX(x, y - 1)]; interior[2] = true; }
            if (y == GY) { imp[3] = 0.0; interior[3] = false; }
            else { imp[3] = I[IDX(x, y + 1)]; interior[3] = true; }
            double sumI = 0.0;
            for (int dd = 0; dd < 4; ++dd) {
                if (interior[dd] && imp[dd] < floorVal) imp[dd] = floorVal;
                if (imp[dd] < 0.0) imp[dd] = 0.0;
                sumI += imp[dd];
            }
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
                q = 0.25;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                for (int dd = 0; dd < 4; ++dd) {
                    cum += imp[dd];
                    if (r < cum) { dir = dd; break; }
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

// ===================== 3D layered helpers =====================
static int IDX3(int x, int y, int z) { return (z - 1) * GX * GY + (y - 1) * GX + (x - 1); }
static int NN3() { return GX * GY * GZ; }
static double sGrid3(int y) { return 1.0 - aLayer(y); }

struct BasisY {
    std::vector<double> lam, b;
    std::vector<std::vector<double>> vec;
};
static BasisY buildBasisY() {
    const int n = GY;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        M[i][i] = 6.0 / sGrid3(i + 1);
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
        for (int i = 0; i < n; ++i) { B.vec[m][i] = vec[k][i]; sum += vec[k][i]; }
        B.b[m] = sum;
    }
    return B;
}
struct ZBasis {
    std::vector<double> mu, d;
    std::vector<std::vector<double>> psi;
};
static ZBasis buildZBasis() {
    ZBasis Z;
    Z.mu.assign(GZ + 1, 0.0);
    Z.d.assign(GZ + 1, 0.0);
    Z.psi.assign(GZ + 1, std::vector<double>(GZ + 1, 0.0));
    for (int l = 1; l <= GZ; ++l) {
        Z.mu[l] = 2.0 * std::cos(PI * l / (GZ + 1));
        double sum = 0.0;
        for (int z = 1; z <= GZ; ++z) {
            Z.psi[l][z] = std::sqrt(2.0 / (GZ + 1)) * std::sin(PI * l * z / (GZ + 1));
            sum += Z.psi[l][z];
        }
        Z.d[l] = sum;
    }
    return Z;
}
struct Mode3 { int my, l; double sigma, kappa, W; };
static std::vector<Mode3> buildModes3(const BasisY& BY, const ZBasis& ZB, double& mn) {
    std::vector<Mode3> modes;
    mn = 1e300;
    for (int my = 0; my < GY; ++my)
        for (int l = 1; l <= GZ; ++l) {
            double sigma = BY.lam[my] - ZB.mu[l];
            mn = std::min(mn, sigma);
            double W = BY.b[my] * ZB.d[l];
            if (std::fabs(W) < 1e-9) continue;
            Mode3 Md;
            Md.my = my; Md.l = l; Md.sigma = sigma;
            Md.kappa = std::acosh(sigma / 2.0); Md.W = W;
            modes.push_back(Md);
        }
    std::sort(modes.begin(), modes.end(),
              [](const Mode3& a, const Mode3& b) { return a.sigma < b.sigma; });
    return modes;
}
static std::vector<double> buildField3(int K, const BasisY& BY, const ZBasis& ZB,
                                       const std::vector<Mode3>& modes) {
    std::vector<double> I(NN3(), 0.0);
    std::vector<double> xf(GX + 1, 0.0);
    int Kuse = std::min(K, static_cast<int>(modes.size()));
    for (int mm = 0; mm < Kuse; ++mm) {
        const Mode3& Md = modes[mm];
        double invden = 1.0 / std::sinh(Md.kappa * (GX + 1));
        for (int x = 1; x <= GX; ++x) xf[x] = std::sinh(Md.kappa * x) * invden;
        for (int z = 1; z <= GZ; ++z) {
            double psiz = ZB.psi[Md.l][z];
            for (int y = 1; y <= GY; ++y) {
                double coef = Md.W * BY.vec[Md.my][y - 1] * psiz;
                for (int x = 1; x <= GX; ++x) I[IDX3(x, y, z)] += coef * xf[x];
            }
        }
    }
    return I;
}
static std::vector<double> solveDense3() {
    int N = NN3();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int z = 1; z <= GZ; ++z)
        for (int y = 1; y <= GY; ++y)
            for (int x = 1; x <= GX; ++x) {
                int i = IDX3(x, y, z);
                double si = sGrid3(y);
                A[i][i] = 1.0;
                if (x > 1) A[i][IDX3(x - 1, y, z)] -= si / 6.0;
                if (x == GX) b[i] += si / 6.0;
                else A[i][IDX3(x + 1, y, z)] -= si / 6.0;
                if (y > 1) A[i][IDX3(x, y - 1, z)] -= si / 6.0;
                if (y < GY) A[i][IDX3(x, y + 1, z)] -= si / 6.0;
                if (z > 1) A[i][IDX3(x, y, z - 1)] -= si / 6.0;
                if (z < GZ) A[i][IDX3(x, y, z + 1)] -= si / 6.0;
            }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < N; ++r)
            if (std::fabs(A[r][col]) > best) { best = std::fabs(A[r][col]); piv = r; }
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
static double analog3(std::mt19937_64& rng, int sx, int sy, int sz, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    while (true) {
        ++coll;
        if (U(rng) < aLayer(y)) return 0.0;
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
}
static double ic3(std::mt19937_64& rng, int sx, int sy, int sz, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid3(y);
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
}
static double dir3(std::mt19937_64& rng, int sx, int sy, int sz,
                   const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = sx, y = sy, z = sz;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid3(y);
        double imp[6];
        imp[0] = (x == 1) ? 0.0 : I[IDX3(x - 1, y, z)];
        imp[1] = (x == GX) ? 1.0 : I[IDX3(x + 1, y, z)];
        imp[2] = (y == 1) ? 0.0 : I[IDX3(x, y - 1, z)];
        imp[3] = (y == GY) ? 0.0 : I[IDX3(x, y + 1, z)];
        imp[4] = (z == 1) ? 0.0 : I[IDX3(x, y, z - 1)];
        imp[5] = (z == GZ) ? 0.0 : I[IDX3(x, y, z + 1)];
        double sumI = 0.0;
        for (int dd = 0; dd < 6; ++dd) { if (imp[dd] < 0.0) imp[dd] = 0.0; sumI += imp[dd]; }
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
}

struct Stat { double mean, se, z, collPerRoot, usPerRoot, fom; };

int main() {
    volatile double sink = 0.0;
    const long long H = 50000;
    const std::uint64_t baseSeed = 20261223ULL;
    bool anyFail = false;

    auto timeFn = [&](auto fn, int reps) {
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) sink += fn();
        auto t1 = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::micro>(t1 - t0).count() / reps;
    };
    auto needH = [&](double se, double tRef, double rel) {
        if (se <= 0.0) return 1.0;
        double q = se / (rel * tRef);
        double h = static_cast<double>(H) * q * q;
        return std::max(1.0, h);
    };
    auto tTotalSec = [&](double setupUs, double usPerRoot, double se, double tRef, double rel) {
        double hn = needH(se, tRef, rel);
        return (setupUs + hn * usPerRoot) * 1e-6;
    };

    std::cout << "Exp028: total wall time to reach the SAME relative accuracy (setup included)\n";
    std::cout << "H=" << H << " baseSeed=" << baseSeed
              << "; H_needed = max(1, H*(SE/(rel*T_ref))^2); T_total = setup + H_needed*us/root\n";
    std::cout << std::setprecision(6) << std::fixed;

    // ---------------- Case 1: 2D layered (separable) ----------------
    {
        Model2 m;
        std::vector<double> T = solveDense2(m);
        double tRef = T[IDX(4, 4)];
        std::vector<double> sY(GY);
        for (int y = 1; y <= GY; ++y) sY[y - 1] = 1.0 - aLayer(y);
        Basis B = buildBasis(sY);
        std::vector<double> F5 = buildField(B, 5);
        std::vector<double> F7 = buildField(B, 7);
        const double kMid = std::acosh(2.0 / 0.90 - 1.0);
        std::vector<double> Iexp(NNODES());
        for (int y = 1; y <= GY; ++y)
            for (int x = 1; x <= GX; ++x)
                Iexp[IDX(x, y)] = std::exp(-kMid * (GX + 1 - x));

        double setupSep5 = timeFn([&]() { Basis b = buildBasis(sY); auto F = buildField(b, 5); return F[0]; }, 100);
        double setupSep7 = timeFn([&]() { Basis b = buildBasis(sY); auto F = buildField(b, 7); return F[0]; }, 100);
        double setupDense = timeFn([&]() { auto T2 = solveDense2(m); return T2[0]; }, 20);

        struct MDef { std::string name; int kind; const std::vector<double>* I; double setup; uint64_t seed; };
        std::vector<MDef> defs = {
            {"Analog", 0, nullptr, 0.0, baseSeed + 1},
            {"ImplicitCapture", 1, nullptr, 0.0, baseSeed + 2},
            {"DirBias-const-3to1", 3, nullptr, 0.0, baseSeed + 6},
            {"DirBias-expMid", 2, &Iexp, 0.0, baseSeed + 7},
            {"DirBias-sep-K5", 2, &F5, setupSep5, baseSeed + 20},
            {"DirBias-sep-K7", 2, &F7, setupSep7, baseSeed + 21},
            {"DirBias-dense-exact", 2, &T, setupDense, baseSeed + 3},
        };
        std::cout << "\n=== Case 1: 2D layered 8x8 (separable), T_ref=" << tRef << " ===\n";
        std::cout << "| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|\n";
        for (const MDef& d : defs) {
            std::mt19937_64 rng(d.seed);
            long long coll = 0;
            double sum = 0.0, sq = 0.0;
            double fl = 0.0;
            if (d.I) {
                double mn = 1e300;
                for (double v : *d.I) mn = std::min(mn, v);
                if (mn <= 0.0) fl = 0.001 * maxField2(*d.I);
            }
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                double sc;
                if (d.kind == 0) sc = analog2(rng, m, 4, 4, coll);
                else if (d.kind == 1) sc = ic2(rng, m, 4, 4, coll);
                else if (d.kind == 3) sc = dir2(rng, m, 4, 4, T, 0, 0.0, coll);
                else sc = dir2(rng, m, 4, 4, *d.I, 1, fl, coll);
                sum += sc; sq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / H;
            double var = (sq - sum * sum / H) / (H - 1);
            if (var < 0) var = 0;
            double se = std::sqrt(var / H);
            double z = (se > 0) ? (mean - tRef) / se : std::numeric_limits<double>::infinity();
            double usPerRoot = (sec * 1e6) / H;
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) anyFail = true;
            double hn = needH(se, tRef, 1e-3);
            std::cout << "| " << d.name << " | " << d.setup << " | " << usPerRoot << " | "
                      << std::scientific << std::setprecision(3) << se << " | "
                      << std::fixed << std::setprecision(3) << z << " | "
                      << hn << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-2)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-3)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-4)
                      << std::fixed << std::setprecision(6) << " |\n";
        }
    }

    // ---------------- Case 2: 2D non-separable barrier ----------------
    {
        Model2 m;
        m.bx = {5};
        m.b = 0.15;
        std::vector<double> T = solveDense2(m);
        double tRef = T[IDX(4, 4)];
        std::vector<double> sYavg(GY, 0.0);
        for (int y = 1; y <= GY; ++y) {
            double sum = 0.0;
            for (int x = 1; x <= GX; ++x) sum += m.s(x, y);
            sYavg[y - 1] = sum / GX;
        }
        Basis yB = buildBasis(sYavg);
        std::vector<double> I0 = buildField(yB, 5);
        std::vector<double> R0;
        residual2(I0, m, R0);
        int k99 = haarKForEnergy(R0, 0.99);
        auto stepFull = [&](std::vector<double>& I) {
            std::vector<double> R;
            residual2(I, m, R);
            for (int i = 0; i < NNODES(); ++i) I[i] -= R[i];
        };
        auto stepWave = [&](std::vector<double>& I, int kk) {
            std::vector<double> R;
            residual2(I, m, R);
            std::vector<double> Rh = compressHaar(R, kk);
            for (int i = 0; i < NNODES(); ++i) I[i] -= Rh[i];
        };
        std::vector<double> F16 = I0;
        for (int s = 0; s < 16; ++s) stepFull(F16);
        std::vector<double> FW4 = I0;
        for (int s = 0; s < 4; ++s) stepWave(FW4, k99);
        const double kMid = std::acosh(2.0 / 0.90 - 1.0);
        std::vector<double> Iexp(NNODES());
        for (int y = 1; y <= GY; ++y)
            for (int x = 1; x <= GX; ++x)
                Iexp[IDX(x, y)] = std::exp(-kMid * (GX + 1 - x));

        double setupYavg = timeFn([&]() { Basis b = buildBasis(sYavg); auto F = buildField(b, 5); return F[0]; }, 100);
        double setupFull16 = timeFn([&]() {
            Basis b = buildBasis(sYavg);
            auto F = buildField(b, 5);
            for (int s = 0; s < 16; ++s) {
                std::vector<double> R;
                residual2(F, m, R);
                for (int i = 0; i < NNODES(); ++i) F[i] -= R[i];
            }
            return F[0];
        }, 20);
        double setupWave4 = timeFn([&]() {
            Basis b = buildBasis(sYavg);
            auto F = buildField(b, 5);
            for (int s = 0; s < 4; ++s) {
                std::vector<double> R;
                residual2(F, m, R);
                std::vector<double> Rh = compressHaar(R, k99);
                for (int i = 0; i < NNODES(); ++i) F[i] -= Rh[i];
            }
            return F[0];
        }, 20);
        double setupDense = timeFn([&]() { auto T2 = solveDense2(m); return T2[0]; }, 20);

        struct MDef { std::string name; int kind; const std::vector<double>* I; double setup; uint64_t seed; };
        std::vector<MDef> defs = {
            {"Analog", 0, nullptr, 0.0, baseSeed + 1},
            {"ImplicitCapture", 1, nullptr, 0.0, baseSeed + 2},
            {"DirBias-const-3to1", 3, nullptr, 0.0, baseSeed + 6},
            {"DirBias-expMid", 2, &Iexp, 0.0, baseSeed + 7},
            {"DirBias-yavg-K5", 2, &I0, setupYavg, baseSeed + 20},
            {"DirBias-residual-full16", 2, &F16, setupFull16, baseSeed + 21},
            {"DirBias-residual-wave4k99", 2, &FW4, setupWave4, baseSeed + 24},
            {"DirBias-dense-exact", 2, &T, setupDense, baseSeed + 3},
        };
        std::cout << "\n=== Case 2: 2D non-separable barrier x5 b=0.15, T_ref=" << tRef << " ===\n";
        std::cout << "| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|\n";
        for (const MDef& d : defs) {
            std::mt19937_64 rng(d.seed);
            long long coll = 0;
            double sum = 0.0, sq = 0.0;
            double fl = 0.0;
            if (d.I) {
                double mn = 1e300;
                for (double v : *d.I) mn = std::min(mn, v);
                if (mn <= 0.0) fl = 0.001 * maxField2(*d.I);
            }
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                double sc;
                if (d.kind == 0) sc = analog2(rng, m, 4, 4, coll);
                else if (d.kind == 1) sc = ic2(rng, m, 4, 4, coll);
                else if (d.kind == 3) sc = dir2(rng, m, 4, 4, T, 0, 0.0, coll);
                else sc = dir2(rng, m, 4, 4, *d.I, 1, fl, coll);
                sum += sc; sq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / H;
            double var = (sq - sum * sum / H) / (H - 1);
            if (var < 0) var = 0;
            double se = std::sqrt(var / H);
            double z = (se > 0) ? (mean - tRef) / se : std::numeric_limits<double>::infinity();
            double usPerRoot = (sec * 1e6) / H;
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) anyFail = true;
            double hn = needH(se, tRef, 1e-3);
            std::cout << "| " << d.name << " | " << d.setup << " | " << usPerRoot << " | "
                      << std::scientific << std::setprecision(3) << se << " | "
                      << std::fixed << std::setprecision(3) << z << " | "
                      << hn << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-2)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-3)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-4)
                      << std::fixed << std::setprecision(6) << " |\n";
        }
    }

    // ---------------- Case 3: 3D layered ----------------
    {
        std::vector<double> T = solveDense3();
        double tRef = T[IDX3(4, 4, 4)];
        BasisY BY = buildBasisY();
        ZBasis ZB = buildZBasis();
        double mn;
        std::vector<Mode3> modes = buildModes3(BY, ZB, mn);
        std::vector<double> F4 = buildField3(4, BY, ZB, modes);
        std::vector<double> F8 = buildField3(8, BY, ZB, modes);
        std::vector<double> F16 = buildField3(16, BY, ZB, modes);
        auto sepSetup = [&](int K) {
            return timeFn([&]() {
                BasisY b = buildBasisY();
                ZBasis z = buildZBasis();
                double mm;
                auto md = buildModes3(b, z, mm);
                auto F = buildField3(K, b, z, md);
                return F[0];
            }, 50);
        };
        double setup4 = sepSetup(4);
        double setup8 = sepSetup(8);
        double setup16 = sepSetup(16);
        double setupDense = timeFn([&]() { auto T2 = solveDense3(); return T2[0]; }, 2);

        struct MDef { std::string name; int kind; const std::vector<double>* I; double setup; uint64_t seed; };
        std::vector<MDef> defs = {
            {"Analog", 0, nullptr, 0.0, baseSeed + 1},
            {"ImplicitCapture", 1, nullptr, 0.0, baseSeed + 2},
            {"DirBias-mode-K4", 2, &F4, setup4, baseSeed + 12},
            {"DirBias-mode-K8", 2, &F8, setup8, baseSeed + 13},
            {"DirBias-mode-K16", 2, &F16, setup16, baseSeed + 14},
            {"DirBias-dense-exact", 2, &T, setupDense, baseSeed + 3},
        };
        std::cout << "\n=== Case 3: 3D layered 8x8x8, T_ref=" << tRef << " ===\n";
        std::cout << "| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|\n";
        for (const MDef& d : defs) {
            std::mt19937_64 rng(d.seed);
            long long coll = 0;
            double sum = 0.0, sq = 0.0;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                double sc;
                if (d.kind == 0) sc = analog3(rng, 4, 4, 4, coll);
                else if (d.kind == 1) sc = ic3(rng, 4, 4, 4, coll);
                else sc = dir3(rng, 4, 4, 4, *d.I, coll);
                sum += sc; sq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / H;
            double var = (sq - sum * sum / H) / (H - 1);
            if (var < 0) var = 0;
            double se = std::sqrt(var / H);
            double z = (se > 0) ? (mean - tRef) / se : std::numeric_limits<double>::infinity();
            double usPerRoot = (sec * 1e6) / H;
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) anyFail = true;
            double hn = needH(se, tRef, 1e-3);
            std::cout << "| " << d.name << " | " << d.setup << " | " << usPerRoot << " | "
                      << std::scientific << std::setprecision(3) << se << " | "
                      << std::fixed << std::setprecision(3) << z << " | "
                      << hn << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-2)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-3)
                      << " | " << tTotalSec(d.setup, usPerRoot, se, tRef, 1e-4)
                      << std::fixed << std::setprecision(6) << " |\n";
        }
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (all methods |z|<=3): " << (anyFail ? "CHECK FAILED" : "ALL OK") << "\n";
    std::cout << "\nnote: T_tot = setup + H_needed * us/root, H_needed = max(1, H*(SE/(rel*T_ref))^2).\n";
    std::cout << "      Zero-variance exact fields use H_needed=1 (one sample).\n";
    std::cout << "      Setup times: dense solve, separable basis+field, residual steps, Haar transforms.\n";
    std::cout << "      Timing is machine/load dependent; deterministic SE values are reproducible.\n";
    return 0;
}
