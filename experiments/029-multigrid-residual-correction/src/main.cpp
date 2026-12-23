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
static int LX[4] = {8, 4, 2, 1};
static int LY[4] = {8, 4, 2, 1};
static int LN[4] = {64, 16, 4, 1};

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
static double maxField2(const std::vector<double>& I) {
    double mx = 0.0;
    for (double v : I) mx = std::max(mx, v);
    return mx;
}
static double fieldMaxErr(const std::vector<double>& I, const std::vector<double>& T) {
    double md = 0.0;
    for (int i = 0; i < NNODES(); ++i) md = std::max(md, std::fabs(I[i] - T[i]));
    return md;
}

// ===================== Multigrid (Haar scaling / piecewise-constant Galerkin) =====================
struct MG {
    std::vector<std::vector<double>> L[4];  // levels 1..3 (dense); level 0 uses stencil
    std::vector<double> diag[4];
};

static void prolongAdd(int level, const std::vector<double>& ec, std::vector<double>& ef) {
    int fx = LX[level], fy = LY[level], cx = LX[level + 1];
    for (int y = 0; y < fy; ++y)
        for (int x = 0; x < fx; ++x)
            ef[y * fx + x] += 0.5 * ec[(y / 2) * cx + (x / 2)];
}
static void restrictF(int level, const std::vector<double>& rf, std::vector<double>& rc) {
    int fx = LX[level], fy = LY[level], cx = LX[level + 1], cy = LY[level + 1];
    rc.assign(cx * cy, 0.0);
    for (int y = 0; y < fy; ++y)
        for (int x = 0; x < fx; ++x)
            rc[(y / 2) * cx + (x / 2)] += 0.5 * rf[y * fx + x];
}
// Apply L = I - K at a level (level 0 via stencil; coarser via dense Galerkin matrix).
static void applyL(const Model2& m, const MG& mg, int level,
                   const std::vector<double>& v, std::vector<double>& out) {
    int nx = LX[level], ny = LY[level];
    out.assign(nx * ny, 0.0);
    if (level == 0) {
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x) {
                int i = y * nx + x;
                double sum = 0.0;
                if (x > 0) sum += v[y * nx + (x - 1)];
                if (x < nx - 1) sum += v[y * nx + (x + 1)];
                if (y > 0) sum += v[(y - 1) * nx + x];
                if (y < ny - 1) sum += v[(y + 1) * nx + x];
                out[i] = v[i] - (m.s(x + 1, y + 1) / 4.0) * sum;
            }
    } else {
        int n = nx * ny;
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int j = 0; j < n; ++j) s += mg.L[level][i][j] * v[j];
            out[i] = s;
        }
    }
}
static MG buildMG(const Model2& m) {
    MG mg;
    mg.diag[0].assign(LN[0], 1.0);
    for (int level = 1; level <= 3; ++level) {
        int nf = LN[level - 1], nc = LN[level];
        mg.L[level].assign(nc, std::vector<double>(nc, 0.0));
        for (int b = 0; b < nc; ++b) {
            std::vector<double> ec(nc, 0.0); ec[b] = 1.0;
            std::vector<double> ef(nf, 0.0); prolongAdd(level - 1, ec, ef);
            std::vector<double> q; applyL(m, mg, level - 1, ef, q);
            std::vector<double> rc; restrictF(level - 1, q, rc);
            for (int i = 0; i < nc; ++i) mg.L[level][i][b] = rc[i];
        }
        mg.diag[level].resize(nc);
        for (int i = 0; i < nc; ++i) mg.diag[level][i] = mg.L[level][i][i];
    }
    return mg;
}
static void smoothLevel(const Model2& m, const MG& mg, int level,
                        std::vector<double>& e, const std::vector<double>& rhs,
                        double omega, int nu) {
    int n = LN[level];
    std::vector<double> Le;
    for (int it = 0; it < nu; ++it) {
        applyL(m, mg, level, e, Le);
        for (int i = 0; i < n; ++i)
            e[i] += omega * (rhs[i] - Le[i]) / mg.diag[level][i];
    }
}
static std::vector<double> vcycle(const Model2& m, const MG& mg, int level,
                                  const std::vector<double>& rhs,
                                  double omega, int nu) {
    int n = LN[level];
    if (level == 3) {
        std::vector<double> e(n, 0.0);
        if (std::fabs(mg.L[3][0][0]) > 1e-15) e[0] = rhs[0] / mg.L[3][0][0];
        return e;
    }
    std::vector<double> e(n, 0.0);
    smoothLevel(m, mg, level, e, rhs, omega, nu);
    std::vector<double> Le;
    applyL(m, mg, level, e, Le);
    std::vector<double> r(n);
    for (int i = 0; i < n; ++i) r[i] = rhs[i] - Le[i];
    std::vector<double> rc;
    restrictF(level, r, rc);
    std::vector<double> ec = vcycle(m, mg, level + 1, rc, omega, nu);
    prolongAdd(level, ec, e);
    smoothLevel(m, mg, level, e, rhs, omega, nu);
    return e;
}
// Solve L e = -R by one V-cycle and add to field f.
static void applyVcycle(const std::vector<double>& f, const Model2& m, const MG& mg,
                        std::vector<double>& out, double omega, int nu) {
    std::vector<double> R;
    residual2(f, m, R);
    std::vector<double> rhs(R.size());
    for (size_t i = 0; i < R.size(); ++i) rhs[i] = -R[i];
    std::vector<double> e = vcycle(m, mg, 0, rhs, omega, nu);
    out.resize(f.size());
    for (size_t i = 0; i < f.size(); ++i) out[i] = f[i] + e[i];
}

// ---- MC trials ----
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
static double dir2(std::mt19937_64& rng, const Model2& m, int x0, int y0,
                   const std::vector<double>& I, double floorVal, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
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
    const double omega = 0.7;
    const int nu = 2;
    volatile double sink = 0.0;

    std::cout << "Exp029: multigrid (Haar-scaling Galerkin) residual correction vs Jacobi\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << srcX << "," << srcY
              << ") H=" << H << " baseSeed=" << baseSeed << "\n";
    std::cout << "V-cycle: pre/post damped Jacobi (omega=0.7, nu=2), Galerkin P^T L P, 8->4->2->1\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case { std::string name; std::vector<int> bx; double b; };
    std::vector<Case> cases = {
        {"single x5 b=0.15", {5}, 0.15},
        {"double x5,7 b=0.15", {5, 7}, 0.15},
    };
    bool anyFail = false;

    auto timeFn = [&](auto fn, int reps) {
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) sink += fn();
        auto t1 = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::micro>(t1 - t0).count() / reps;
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

        MG mg = buildMG(m);

        // Jacobi and MG corrections
        std::vector<double> F16 = I0, F32 = I0;
        for (int s = 0; s < 16; ++s) {
            std::vector<double> R; residual2(F16, m, R);
            for (int i = 0; i < NNODES(); ++i) F16[i] -= R[i];
        }
        for (int s = 0; s < 32; ++s) {
            std::vector<double> R; residual2(F32, m, R);
            for (int i = 0; i < NNODES(); ++i) F32[i] -= R[i];
        }
        std::vector<double> MG1, MG2, MG4;
        applyVcycle(I0, m, mg, MG1, omega, nu);
        applyVcycle(MG1, m, mg, MG2, omega, nu);
        MG4 = MG2;
        for (int s = 0; s < 2; ++s) {
            std::vector<double> tmp;
            applyVcycle(MG4, m, mg, tmp, omega, nu);
            MG4 = tmp;
        }

        std::cout << "\n=== case: " << cs.name << " (T_ref=" << tRef << ") ===\n";

        // Convergence: Jacobi steps vs MG cycles
        auto jacErrAt = [&](int steps) {
            std::vector<double> f = I0;
            for (int s = 0; s < steps; ++s) {
                std::vector<double> R; residual2(f, m, R);
                for (int i = 0; i < NNODES(); ++i) f[i] -= R[i];
            }
            return fieldMaxErr(f, T);
        };
        auto mgErrAt = [&](int cyc) {
            std::vector<double> f = I0;
            for (int c = 0; c < cyc; ++c) {
                std::vector<double> tmp; applyVcycle(f, m, mg, tmp, omega, nu); f = tmp;
            }
            return fieldMaxErr(f, T);
        };
        std::cout << "convergence max|I-T|: Jacobi m=1,2,4,8,16,32:";
        for (int mm : {1, 2, 4, 8, 16, 32})
            std::cout << " " << std::scientific << std::setprecision(3) << jacErrAt(mm);
        std::cout << "\n                       MG cycles c=1,2,4,8:";
        for (int cc : {1, 2, 4, 8})
            std::cout << " " << std::scientific << std::setprecision(3) << mgErrAt(cc);
        std::cout << std::fixed << std::setprecision(6) << "\n";

        double jacStepUs = timeFn([&]() {
            std::vector<double> f = I0;
            std::vector<double> R; residual2(f, m, R);
            for (int i = 0; i < NNODES(); ++i) f[i] -= R[i];
            return f[0];
        }, 500);
        double vcycleUs = timeFn([&]() {
            std::vector<double> o; applyVcycle(I0, m, mg, o, omega, nu); return o[0];
        }, 200);
        double ratio = vcycleUs / jacStepUs;
        std::cout << "timing: Jacobi step=" << jacStepUs << " us, V-cycle=" << vcycleUs
                  << " us (" << ratio << " Jacobi-step units)\n";
        std::cout << "| target err | Jacobi m | Jacobi us | MG c | MG us | Jacobi/MG time |\n";
        std::cout << "|---|---|---|---|---|---|\n";
        double tols[4] = {1e-3, 1e-4, 1e-5, 1e-6};
        for (double tol : tols) {
            int jm = -1, mc = -1;
            for (int s = 1; s <= 128 && jm < 0; ++s)
                if (jacErrAt(s) < tol) jm = s;
            for (int c = 1; c <= 32 && mc < 0; ++c)
                if (mgErrAt(c) < tol) mc = c;
            double tj = (jm > 0 ? jm * jacStepUs : 0.0);
            double tm = (mc > 0 ? mc * vcycleUs : 0.0);
            std::cout << "| " << std::scientific << std::setprecision(1) << tol
                      << std::fixed << std::setprecision(6) << " | " << jm << " | " << tj
                      << " | " << mc << " | " << tm << " | "
                      << (tm > 0 ? tj / tm : 0.0) << " |\n";
        }

        // field diagnostics
        std::cout << "field diagnostics:\n";
        std::cout << "| field | max|I-T| | min(I) | nonpos |\n";
        std::cout << "|---|---|---|---|\n";
        struct FC { std::string name; const std::vector<double>* I; };
        std::vector<FC> fcs = {
            {"yavgK5", &I0}, {"full-16", &F16}, {"full-32", &F32},
            {"mg-1", &MG1}, {"mg-2", &MG2}, {"mg-4", &MG4},
        };
        for (const FC& f : fcs) {
            double mn = 1e300; int np = 0;
            for (int i = 0; i < NNODES(); ++i) { mn = std::min(mn, (*f.I)[i]); if ((*f.I)[i] <= 0) ++np; }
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
            {"DirBias-full-32", 2, &F32, baseSeed + 22},
            {"DirBias-mg-1", 2, &MG1, baseSeed + 30},
            {"DirBias-mg-2", 2, &MG2, baseSeed + 31},
            {"DirBias-mg-4", 2, &MG4, baseSeed + 32},
        };
        std::cout << "\n| method | mean | SE | z | coll/root | us/root | FOM |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        for (const Def& d : defs) {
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
                if (d.kind == 0) sc = analog2(rng, m, srcX, srcY, coll);
                else if (d.kind == 1) sc = ic2(rng, m, srcX, srcY, coll);
                else sc = dir2(rng, m, srcX, srcY, *d.I, fl, coll);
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
            double fom = 0.0;
            if (mean > 0.0 && sec > 0.0)
                fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                                 : std::numeric_limits<double>::infinity();
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) anyFail = true;
            std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                      << " | " << (static_cast<double>(coll) / H) << " | " << usPerRoot
                      << " | " << std::scientific << std::setprecision(3) << fom
                      << std::fixed << std::setprecision(6) << " |"
                      << (ok ? "" : " CHECK FAILED") << "\n";
        }
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (all methods |z|<=3): " << (anyFail ? "CHECK FAILED" : "ALL OK") << "\n";
    std::cout << "\nnote: MG solves L e = -R with L=I-K via V-cycle (Haar-scaling coarse spaces,\n";
    std::cout << "      Galerkin coarse operators P^T L P, damped Jacobi pre/post smoothing).\n";
    std::cout << "      Jacobi full-m = m steps of f <- f - R (error operator K^m).\n";
    std::cout << "      Sampling uses support-preserving floor (0.1% max) for interior neighbors.\n";
    return 0;
}
