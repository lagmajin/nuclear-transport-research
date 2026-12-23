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
    for (int y = 1; y <= GY; ++y)
        for (int x = 1; x <= GX; ++x) {
            double val = 0.0;
            for (int m = 0; m < K; ++m) {
                double kk = B.kappa[m];
                val += B.vec[m][y - 1] * B.b[m] * std::sinh(kk * x) / std::sinh(kk * (GX + 1));
            }
            I[IDX(x, y)] = val;
        }
    return I;
}
static std::vector<double> solveDense2(const Model2& m) {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y)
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
static double minField2(const std::vector<double>& I) {
    double mn = 1e300;
    for (double v : I) mn = std::min(mn, v);
    return mn;
}
static double fieldMaxErr(const std::vector<double>& I, const std::vector<double>& T) {
    double md = 0.0;
    for (int i = 0; i < NNODES(); ++i) md = std::max(md, std::fabs(I[i] - T[i]));
    return md;
}

static double analog2(std::mt19937_64& rng, const Model2& m, int x0, int y0, long long& coll) {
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
static double ic2(std::mt19937_64& rng, const Model2& m, int x0, int y0, long long& coll) {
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
// Direction bias with clamping of negative importance to 0 (no floor; fields are
// pre-processed to satisfy support). Callers pass nonneg fields, except the naive control.
static double dir2(std::mt19937_64& rng, const Model2& m, int x0, int y0,
                   const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
        double imp[4];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
        if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
        if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
        double sumI = 0.0;
        for (int dd = 0; dd < 4; ++dd) { if (imp[dd] < 0.0) imp[dd] = 0.0; sumI += imp[dd]; }
        int dir = 3;
        double q = 0.25;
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
    const int srcX = 4, srcY = 4;
    const long long H = 50000;
    const std::uint64_t baseSeed = 20261223ULL;
    volatile double sink = 0.0;

    std::cout << "Exp030: positivity/support-preserving residual correction design\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << srcX << "," << srcY
              << ") H=" << H << " baseSeed=" << baseSeed << "\n";
    std::cout << "I0 = yavg-K5; residual R0; Haar k90; compare naive-clamp0 / fixed floor /\n";
    std::cout << "damped I0-alpha*Rhat (line search) / conservative compression k_pos.\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; std::vector<int> bx; double b; };
    std::vector<Case> cases = {
        {"single x5 b=0.15", {5}, 0.15},
        {"double x5,7 b=0.15", {5, 7}, 0.15},
    };
    bool anyFail = false;
    std::string failList;

    auto addFail = [&](const std::string& n) {
        anyFail = true;
        if (failList.find(n) == std::string::npos) {
            if (!failList.empty()) failList += ", ";
            failList += n;
        }
    };

    for (const Case& cs : cases) {
        Model2 m;
        m.bx = cs.bx;
        m.b = cs.b;
        std::vector<double> T = solveDense2(m);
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
        residual2(I0, m, R0);
        int k90 = haarKForEnergy(R0, 0.90);
        std::vector<double> Rhat = compressHaar(R0, k90);
        std::vector<double> Fraw(NNODES());
        for (int i = 0; i < NNODES(); ++i) Fraw[i] = I0[i] - Rhat[i];
        double maxF = maxField2(Fraw);

        // fixed floors (applied to interior field values)
        std::vector<std::vector<double>> Ffloor(3);
        double fracs[3] = {0.001, 0.01, 0.05};
        for (int fi = 0; fi < 3; ++fi) {
            Ffloor[fi] = Fraw;
            double flo = fracs[fi] * maxF;
            for (int i = 0; i < NNODES(); ++i) Ffloor[fi][i] = std::max(Ffloor[fi][i], flo);
        }

        // damped correction with line search: I0 - alpha*Rhat strictly positive
        std::vector<double> Fdamp1(NNODES()), Fdamp2(NNODES());
        double alpha1 = 1.0, alpha2 = 1.0;
        double minI0 = minField2(I0), maxI0 = maxField2(I0);
        {
            double eps1 = std::min(0.001 * maxI0, 0.5 * minI0);
            double a = 1.0;
            for (int i = 0; i < NNODES(); ++i)
                if (Rhat[i] > 1e-15) a = std::min(a, (I0[i] - eps1) / Rhat[i]);
            alpha1 = std::max(0.0, std::min(1.0, a));
            for (int i = 0; i < NNODES(); ++i) Fdamp1[i] = I0[i] - alpha1 * Rhat[i];
        }
        {
            double eps2 = std::min(0.01 * maxI0, 0.5 * minI0);
            double a = 1.0;
            for (int i = 0; i < NNODES(); ++i)
                if (Rhat[i] > 1e-15) a = std::min(a, (I0[i] - eps2) / Rhat[i]);
            alpha2 = std::max(0.0, std::min(1.0, a));
            for (int i = 0; i < NNODES(); ++i) Fdamp2[i] = I0[i] - alpha2 * Rhat[i];
        }

        // conservative compression: smallest k with I0 - R_hat_k > 0
        int kpos = -1;
        std::vector<double> Fkpos(NNODES());
        for (int k = 1; k <= NNODES(); ++k) {
            std::vector<double> Rh = compressHaar(R0, k);
            bool pos = true;
            for (int i = 0; i < NNODES(); ++i) {
                Fkpos[i] = I0[i] - Rh[i];
                if (Fkpos[i] <= 0.0) pos = false;
            }
            if (pos) { kpos = k; break; }
        }

        // full16 for reference
        std::vector<double> F16 = I0;
        for (int s = 0; s < 16; ++s) {
            std::vector<double> R;
            residual2(F16, m, R);
            for (int i = 0; i < NNODES(); ++i) F16[i] -= R[i];
        }

        std::cout << "\n=== case: " << cs.name << " (T_ref=" << tRef
                  << ", k90=" << k90 << ", alpha1=" << alpha1
                  << ", alpha2=" << alpha2 << ", kpos=" << kpos << ") ===\n";

        std::cout << "field diagnostics:\n";
        std::cout << "| field | max|I-T| | min(I) | nonpos |\n";
        std::cout << "|---|---|---|---|\n";
        struct FC { std::string name; const std::vector<double>* I; };
        std::vector<FC> fcs = {
            {"yavgK5(I0)", &I0}, {"Fraw(k90)", &Fraw},
            {"floor0.1%", &Ffloor[0]}, {"floor1%", &Ffloor[1]}, {"floor5%", &Ffloor[2]},
            {"damped-eps0.1%", &Fdamp1}, {"damped-eps1%", &Fdamp2},
            {"kpos", &Fkpos}, {"full16", &F16},
        };
        for (const FC& f : fcs) {
            double mn = minField2(*f.I);
            int np = 0;
            for (double v : *f.I) if (v <= 0.0) ++np;
            std::cout << "| " << f.name << " | " << std::scientific << std::setprecision(3)
                      << fieldMaxErr(*f.I, T) << " | " << mn << std::fixed
                      << std::setprecision(6) << " | " << np << " |\n";
        }

        struct Def { std::string name; int kind; const std::vector<double>* I; std::uint64_t seed; };
        std::vector<Def> defs = {
            {"Analog", 0, nullptr, baseSeed + 1},
            {"ImplicitCapture", 1, nullptr, baseSeed + 2},
            {"DirBias-exact", 2, &T, baseSeed + 3},
            {"DirBias-yavgK5", 2, &I0, baseSeed + 20},
            {"DirBias-full-16", 2, &F16, baseSeed + 21},
            {"w1k90-naive", 2, &Fraw, baseSeed + 24},
            {"w1k90-floor0.1%", 2, &Ffloor[0], baseSeed + 30},
            {"w1k90-floor1%", 2, &Ffloor[1], baseSeed + 31},
            {"w1k90-floor5%", 2, &Ffloor[2], baseSeed + 32},
            {"w1k90-damped-eps0.1%", 2, &Fdamp1, baseSeed + 33},
            {"w1k90-damped-eps1%", 2, &Fdamp2, baseSeed + 34},
            {"w1k90-kpos", 2, &Fkpos, baseSeed + 35},
        };
        std::cout << "\n| method | mean | SE | z | coll/root | us/root | FOM |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        double maxZ = 0.0;
        for (const Def& d : defs) {
            bool isCtrl = (d.name == "w1k90-naive" || d.name == "w1k90-floor0.1%");
            long long HH = isCtrl ? (10 * H) : H;
            std::mt19937_64 rng(d.seed);
            long long coll = 0;
            double sum = 0.0, sq = 0.0;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < HH; ++h) {
                double sc;
                if (d.kind == 0) sc = analog2(rng, m, srcX, srcY, coll);
                else if (d.kind == 1) sc = ic2(rng, m, srcX, srcY, coll);
                else sc = dir2(rng, m, srcX, srcY, *d.I, coll);
                sum += sc; sq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / HH;
            double var = (sq - sum * sum / HH) / (HH - 1);
            if (var < 0) var = 0;
            double se = std::sqrt(var / HH);
            double z = (se > 0) ? (mean - tRef) / se : std::numeric_limits<double>::infinity();
            double usPerRoot = (sec * 1e6) / HH;
            double fom = 0.0;
            if (mean > 0.0 && sec > 0.0)
                fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                                 : std::numeric_limits<double>::infinity();
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (std::isfinite(z)) maxZ = std::max(maxZ, std::fabs(z));
            if (!ok) addFail(d.name);
            std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                      << " | " << (static_cast<double>(coll) / HH) << " | " << usPerRoot
                      << " | " << std::scientific << std::setprecision(3) << fom
                      << std::fixed << std::setprecision(6) << " |"
                      << (ok ? "" : " CHECK FAILED") << "\n";
        }
        std::cout << "max |z| (finite): " << maxZ << "\n";
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (|z|<=3): " << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "\nnote: w1k90-naive clamps negative importance to 0 -> if an interior node is <=0,\n";
    std::cout << "      q=0 on a positive-payoff direction (support violated) -> bias (expected FAIL).\n";
    std::cout << "      floor variants pre-clamp interior field to >= f*max(Fraw); support preserved.\n";
    std::cout << "      damped variants use I0-alpha*Rhat with alpha from a positivity line search.\n";
    std::cout << "      kpos uses the smallest Haar coefficient count k with I0 - Rhat_k > 0 everywhere.\n";
    std::cout << "      naive & floor0.1% use H=500000 (10x) to separate bias from noise.\n";
    return 0;
}
