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
static const double SQRT1_2 = 0.70710678118654752440;

static int IDX(int x, int y) { return (y - 1) * GX + (x - 1); }
static int NNODES() { return GX * GY; }

static double aLayer(int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double kappaOfS(double s) { return std::acosh(2.0 / s - 1.0); }

struct Model {
    std::vector<int> bx;
    double b;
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

static std::vector<double> solveDense(const Model& m) {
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

// K operator: (K f)_i = (s_i/4) * sum_{4 interior neighbors} f_nbr
static void applyK(const std::vector<double>& f, const Model& m,
                   std::vector<double>& out) {
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double sum = 0.0;
            if (x > 1) sum += f[IDX(x - 1, y)];
            if (x < GX) sum += f[IDX(x + 1, y)];
            if (y > 1) sum += f[IDX(x, y - 1)];
            if (y < GY) sum += f[IDX(x, y + 1)];
            out[IDX(x, y)] = (m.s(x, y) / 4.0) * sum;
        }
    }
}

// Residual R = (I - K) f - b, where b_i = (s_i/4) at x=GX (right escape) else 0.
static void residual(const std::vector<double>& f, const Model& m,
                     std::vector<double>& R) {
    R.assign(NNODES(), 0.0);
    applyK(f, m, R);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double bi = (x == GX) ? (m.s(x, y) / 4.0) : 0.0;
            R[i] = f[i] - R[i] - bi;
        }
    }
}

// ---- 1D/2D orthonormal Haar wavelet transform ----
static void haar1D_fwd(std::vector<double>& a) {
    int n = static_cast<int>(a.size());
    for (int len = n; len >= 2; len >>= 1) {
        for (int i = 0; i < len / 2; ++i) {
            double u = a[i], v = a[i + len / 2];
            a[i] = (u + v) * SQRT1_2;
            a[i + len / 2] = (u - v) * SQRT1_2;
        }
    }
}
static void haar1D_inv(std::vector<double>& a) {
    int n = static_cast<int>(a.size());
    for (int len = 2; len <= n; len <<= 1) {
        for (int i = 0; i < len / 2; ++i) {
            double c = a[i], dd = a[i + len / 2];
            a[i] = (c + dd) * SQRT1_2;
            a[i + len / 2] = (c - dd) * SQRT1_2;
        }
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

// Compress a field to its top-k Haar coefficients (largest magnitude).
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

static int haarKForEnergy(const std::vector<double>& R, double frac, double& totalE) {
    int N = NNODES();
    std::vector<double> c = R;
    haar2D_fwd(c, GX, GY);
    totalE = 0.0;
    for (int i = 0; i < N; ++i) totalE += c[i] * c[i];
    std::vector<double> mag(N);
    for (int i = 0; i < N; ++i) mag[i] = std::fabs(c[i]);
    std::sort(mag.begin(), mag.end(), std::greater<double>());
    double cum = 0.0;
    for (int k = 1; k <= N; ++k) {
        cum += mag[k - 1] * mag[k - 1];
        if (cum >= frac * totalE) return k;
    }
    return N;
}

static double analogFrom(std::mt19937_64& rng, const Model& m,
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

static double icFrom(std::mt19937_64& rng, const Model& m,
                     int x0, int y0, double w, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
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

static double maxField(const std::vector<double>& I) {
    double mx = 0.0;
    for (int i = 0; i < NNODES(); ++i) mx = std::max(mx, I[i]);
    return mx;
}

static double dirFrom(std::mt19937_64& rng, const Model& m,
                      int x0, int y0, double w, const std::vector<double>& I,
                      int dirMode, double floorVal, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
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

static void fieldStats(const std::vector<double>& I, const std::vector<double>& T,
                       double& maxErr, double& minVal, int& nonpos) {
    maxErr = 0.0; minVal = 1e300; nonpos = 0;
    for (int i = 0; i < NNODES(); ++i) {
        maxErr = std::max(maxErr, std::fabs(I[i] - T[i]));
        minVal = std::min(minVal, I[i]);
        if (I[i] <= 0.0) ++nonpos;
    }
}

int main() {
    const int srcX = 4, srcY = 4;
    const long long H = 50000;
    const std::uint64_t baseSeed = 20261223ULL;
    volatile double sink = 0.0;

    std::cout << "Exp027: wavelet (Haar) residual correction of the separable-surrogate adjoint\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << srcX << "," << srcY
              << ") H=" << H << " baseSeed=" << baseSeed << "\n";
    std::cout << "I0 = yavg-K5 surrogate; residual R = I0 - K I0 - b (true operator K with barrier)\n";
    std::cout << "Jacobi correction I <- I - R_m; wavelet-compressed: R_m -> top-k Haar coeffs.\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; std::vector<int> bx; double b; };
    std::vector<Case> cases = {
        {"single x5 b=0.15", {5}, 0.15},
        {"double x5,7 b=0.15", {5, 7}, 0.15},
    };
    bool anyFail = false;
    std::string failList;

    for (const Case& cs : cases) {
        Model m;
        m.bx = cs.bx;
        m.b = cs.b;
        std::vector<double> T = solveDense(m);
        double tRef = T[IDX(srcX, srcY)];

        std::vector<double> sYavg(GY, 0.0);
        for (int y = 1; y <= GY; ++y) {
            double sum = 0.0;
            for (int x = 1; x <= GX; ++x) sum += m.s(x, y);
            sYavg[y - 1] = sum / GX;
        }
        Basis yBasis = buildBasis(sYavg);
        std::vector<double> I0 = buildField(yBasis, 5);

        std::vector<double> R0;
        residual(I0, m, R0);
        double totalE = 0.0;
        int k90 = haarKForEnergy(R0, 0.90, totalE);
        double dummy = 0.0;
        int k99 = haarKForEnergy(R0, 0.99, dummy);

        auto stepFull = [&](std::vector<double>& I) {
            std::vector<double> R;
            residual(I, m, R);
            for (int i = 0; i < NNODES(); ++i) I[i] -= R[i];
        };
        auto stepWave = [&](std::vector<double>& I, int keepK) {
            std::vector<double> R;
            residual(I, m, R);
            std::vector<double> Rh = compressHaar(R, keepK);
            for (int i = 0; i < NNODES(); ++i) I[i] -= Rh[i];
        };

        std::vector<double> fFull1 = I0;
        stepFull(fFull1);
        std::vector<double> fFull4 = I0;
        for (int s = 0; s < 4; ++s) stepFull(fFull4);
        std::vector<double> fFull16 = I0;
        for (int s = 0; s < 16; ++s) stepFull(fFull16);
        std::vector<double> fW1k90 = I0;
        stepWave(fW1k90, k90);
        std::vector<double> fW1k99 = I0;
        stepWave(fW1k99, k99);
        std::vector<double> fW4k99 = I0;
        for (int s = 0; s < 4; ++s) stepWave(fW4k99, k99);

        const double kMid = kappaOfS(0.90);
        std::vector<double> I_expMid(NNODES());
        for (int y = 1; y <= GY; ++y)
            for (int x = 1; x <= GX; ++x)
                I_expMid[IDX(x, y)] = std::exp(-kMid * (GX + 1 - x));

        std::cout << "\n=== case: " << cs.name << " ===\n";
        std::cout << "T_ref=" << tRef << " | residual R0: max=" << std::scientific
                  << std::setprecision(3) << [&]() {
                         double mx = 0; for (double r : R0) mx = std::max(mx, std::fabs(r)); return mx;
                     }()
                  << ", energy=" << totalE << " | Haar k(90% E)=" << k90
                  << ", k(99% E)=" << k99 << " of " << NNODES()
                  << std::fixed << std::setprecision(6) << "\n";
        std::cout << "field diagnostics (max|I-T|, min(I), nonpos):\n";
        std::cout << "| field | max|I-T| | min(I) | nonpos |\n";
        std::cout << "|---|---|---|---|\n";
        struct FC { std::string name; const std::vector<double>* I; };
        std::vector<FC> fcs = {
            {"yavgK5(I0)", &I0}, {"full-1", &fFull1}, {"full-4", &fFull4},
            {"full-16", &fFull16}, {"wave1-k90", &fW1k90}, {"wave1-k99", &fW1k99},
            {"wave4-k99", &fW4k99}, {"expMid", &I_expMid},
        };
        for (const FC& f : fcs) {
            double me, mn; int np;
            fieldStats(*f.I, T, me, mn, np);
            std::cout << "| " << f.name << " | " << std::scientific << std::setprecision(3)
                      << me << " | " << mn << std::fixed << std::setprecision(6)
                      << " | " << np << " |\n";
        }

        double flI0 = 0.001 * maxField(I0);
        double flF1 = 0.001 * maxField(fFull1);
        double flF4 = 0.001 * maxField(fFull4);
        double flF16 = 0.001 * maxField(fFull16);
        double flW1k90 = 0.001 * maxField(fW1k90);
        double flW1k99 = 0.001 * maxField(fW1k99);
        double flW4k99 = 0.001 * maxField(fW4k99);

        struct Def { std::string name; int kind; std::uint64_t seed; };
        std::vector<Def> defs = {
            {"Analog", 0, baseSeed + 1},
            {"ImplicitCapture", 1, baseSeed + 2},
            {"DirBias-exact", 2, baseSeed + 3},
            {"DirBias-yavgK5", 3, baseSeed + 20},
            {"DirBias-full-1", 4, baseSeed + 21},
            {"DirBias-full-4", 5, baseSeed + 22},
            {"DirBias-full-16", 6, baseSeed + 23},
            {"DirBias-wave1-k90-floor", 7, baseSeed + 24},
            {"DirBias-wave1-k90-naive", 8, baseSeed + 27},
            {"DirBias-wave1-k99-floor", 9, baseSeed + 25},
            {"DirBias-wave4-k99-floor", 10, baseSeed + 26},
            {"DirBias-const-3to1", 11, baseSeed + 6},
            {"DirBias-expMid", 12, baseSeed + 7},
        };
        std::cout << "\n| method | mean | SE | z | coll/root | us/root | FOM |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        for (const Def& d : defs) {
            std::mt19937_64 rng(d.seed);
            const long long HH = (d.kind == 7 || d.kind == 8) ? (10 * H) : H;
            long long coll = 0;
            double sum = 0.0, sumSq = 0.0;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < HH; ++h) {
                double sc = 0.0;
                switch (d.kind) {
                    case 0: sc = analogFrom(rng, m, srcX, srcY, coll); break;
                    case 1: sc = icFrom(rng, m, srcX, srcY, 1.0, coll); break;
                    case 2: sc = dirFrom(rng, m, srcX, srcY, 1.0, T, 1, 0.0, coll); break;
                    case 3: sc = dirFrom(rng, m, srcX, srcY, 1.0, I0, 1, flI0, coll); break;
                    case 4: sc = dirFrom(rng, m, srcX, srcY, 1.0, fFull1, 1, flF1, coll); break;
                    case 5: sc = dirFrom(rng, m, srcX, srcY, 1.0, fFull4, 1, flF4, coll); break;
                    case 6: sc = dirFrom(rng, m, srcX, srcY, 1.0, fFull16, 1, flF16, coll); break;
                    case 7: sc = dirFrom(rng, m, srcX, srcY, 1.0, fW1k90, 1, flW1k90, coll); break;
                    case 8: sc = dirFrom(rng, m, srcX, srcY, 1.0, fW1k90, 1, 0.0, coll); break;
                    case 9: sc = dirFrom(rng, m, srcX, srcY, 1.0, fW1k99, 1, flW1k99, coll); break;
                    case 10: sc = dirFrom(rng, m, srcX, srcY, 1.0, fW4k99, 1, flW4k99, coll); break;
                    case 11: sc = dirFrom(rng, m, srcX, srcY, 1.0, T, 0, 0.0, coll); break;
                    default: sc = dirFrom(rng, m, srcX, srcY, 1.0, I_expMid, 1, 0.0, coll); break;
                }
                sum += sc;
                sumSq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / HH;
            double var = (sumSq - sum * sum / HH) / (HH - 1);
            if (var < 0.0) var = 0.0;
            double se = std::sqrt(var / HH);
            double bias = mean - tRef;
            double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
            double collPerRoot = static_cast<double>(coll) / HH;
            double usPerRoot = (sec * 1e6) / HH;
            double fom = 0.0;
            if (mean > 0.0 && sec > 0.0)
                fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                                 : std::numeric_limits<double>::infinity();
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) {
                anyFail = true;
                if (failList.find(d.name) == std::string::npos) {
                    if (!failList.empty()) failList += ", ";
                    failList += d.name;
                }
            }
            std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                      << " | " << collPerRoot << " | " << usPerRoot << " | "
                      << std::scientific << std::setprecision(3) << fom
                      << std::fixed << std::setprecision(6) << " |"
                      << (ok ? "" : " CHECK FAILED") << "\n";
        }
    }

    // preprocessing timing
    {
        Model m;
        m.bx = {5};
        m.b = 0.15;
        std::vector<double> R(NNODES(), 0.1), tmp;
        const int reps = 1000;
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) { tmp = compressHaar(R, 16); sink += tmp[0]; }
        auto t1 = std::chrono::steady_clock::now();
        double haarUs = std::chrono::duration<double, std::micro>(t1 - t0).count() / reps;
        std::cout << "\npreprocessing: Haar 2D fwd+threshold+inv (8x8, keep 16) = "
                  << haarUs << " us/call\n";
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "checks (|z|<=3): " << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "\nnote: full-m correction is m Jacobi iterations I<-K I+b (error = K^m (I0-T)).\n";
    std::cout << "      wave-m-k uses Haar top-k compression of the residual at each step.\n";
    std::cout << "      'floor' methods use a support-preserving positive floor (0.1% of max field)\n";
    std::cout << "      on interior neighbors, so q_d>0 on all positive-payoff directions (unbiased).\n";
    std::cout << "      'naive' clamps negative importance to 0: if an interior node becomes <=0, q=0 on\n";
    std::cout << "      that positive-payoff direction -> support violated -> BIAS (see wave1-k90-naive).\n";
    std::cout << "      floor/naive variants use H=500000 (10x) to separate bias from noise.\n";
    return 0;
}
