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

struct ModelG {
    int gx, gy;
    std::vector<int> bx;
    double b;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        for (int xx : bx) if (x == xx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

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
    const int n = static_cast<int>(sY.size());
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
        for (int i = 0; i < n; ++i) { B.vec[m][i] = vec[k][i]; sum += vec[k][i]; }
        B.b[m] = sum;
    }
    return B;
}
static std::vector<double> buildField(const Basis& B, int K, int gx, int gy) {
    std::vector<double> I(gx * gy, 0.0);
    for (int y = 1; y <= gy; ++y)
        for (int x = 1; x <= gx; ++x) {
            double val = 0.0;
            for (int m = 0; m < K; ++m) {
                double kk = B.kappa[m];
                val += B.vec[m][y - 1] * B.b[m] * std::sinh(kk * x) / std::sinh(kk * (gx + 1));
            }
            I[IDXg(x, y, gx)] = val;
        }
    return I;
}
static std::vector<double> solveDense2(const ModelG& m) {
    int N = m.gx * m.gy;
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            int i = IDXg(x, y, m.gx);
            double si = m.s(x, y);
            A[i][i] = 1.0;
            if (x > 1) A[i][IDXg(x - 1, y, m.gx)] -= si / 4.0;
            if (x == m.gx) b[i] += si / 4.0;
            else A[i][IDXg(x + 1, y, m.gx)] -= si / 4.0;
            if (y > 1) A[i][IDXg(x, y - 1, m.gx)] -= si / 4.0;
            if (y < m.gy) A[i][IDXg(x, y + 1, m.gx)] -= si / 4.0;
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
static void residualBuf(const ModelG& m, const std::vector<double>& f,
                        std::vector<double>& R) {
    int gx = m.gx, gy = m.gy;
    for (int y0 = 0; y0 < gy; ++y0)
        for (int x0 = 0; x0 < gx; ++x0) {
            int i = y0 * gx + x0;
            double sum = 0.0;
            if (x0 > 0) sum += f[y0 * gx + (x0 - 1)];
            if (x0 < gx - 1) sum += f[y0 * gx + (x0 + 1)];
            if (y0 > 0) sum += f[(y0 - 1) * gx + x0];
            if (y0 < gy - 1) sum += f[(y0 + 1) * gx + x0];
            double si = m.s(x0 + 1, y0 + 1);
            double Lf = f[i] - (si / 4.0) * sum;
            double bi = (x0 == gx - 1) ? (si / 4.0) : 0.0;
            R[i] = Lf - bi;
        }
}
static double maxErr(const std::vector<double>& I, const std::vector<double>& T) {
    double md = 0.0;
    for (size_t i = 0; i < I.size(); ++i) md = std::max(md, std::fabs(I[i] - T[i]));
    return md;
}
static double minF(const std::vector<double>& I) {
    double mn = 1e300;
    for (double v : I) mn = std::min(mn, v);
    return mn;
}
static double maxF(const std::vector<double>& I) {
    double mx = 0.0;
    for (double v : I) mx = std::max(mx, v);
    return mx;
}

// ---- Optimized MG (preallocated, sparse Galerkin) ----
struct SparseRows { std::vector<std::vector<std::pair<int, double>>> rows; };
struct MG {
    int nlev = 0;
    std::vector<int> sz, nn;
    std::vector<SparseRows> Lop;
    std::vector<std::vector<double>> diag;
    struct WS { std::vector<double> e, r, Le, rc; };
    std::vector<WS> ws;
    std::vector<double> rhs0;
};
static void prolongAdd(int fineSide, const std::vector<double>& ec, std::vector<double>& ef) {
    int cs = fineSide / 2;
    for (int y = 0; y < fineSide; ++y)
        for (int x = 0; x < fineSide; ++x)
            ef[y * fineSide + x] += 0.5 * ec[(y / 2) * cs + (x / 2)];
}
static void restrictF(int fineSide, const std::vector<double>& rf, int coarseSide,
                      std::vector<double>& rc) {
    std::fill(rc.begin(), rc.end(), 0.0);
    for (int y = 0; y < fineSide; ++y)
        for (int x = 0; x < fineSide; ++x)
            rc[(y / 2) * coarseSide + (x / 2)] += 0.5 * rf[y * fineSide + x];
}
static void applyL(const ModelG& m, const MG& mg, int level,
                   const std::vector<double>& v, std::vector<double>& out) {
    int side = mg.sz[level], n = mg.nn[level];
    if (level == 0) {
        for (int y0 = 0; y0 < side; ++y0)
            for (int x0 = 0; x0 < side; ++x0) {
                int i = y0 * side + x0;
                double sum = 0.0;
                if (x0 > 0) sum += v[y0 * side + (x0 - 1)];
                if (x0 < side - 1) sum += v[y0 * side + (x0 + 1)];
                if (y0 > 0) sum += v[(y0 - 1) * side + x0];
                if (y0 < side - 1) sum += v[(y0 + 1) * side + x0];
                out[i] = v[i] - (m.s(x0 + 1, y0 + 1) / 4.0) * sum;
            }
    } else {
        const auto& rows = mg.Lop[level].rows;
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (const auto& pr : rows[i]) s += pr.second * v[pr.first];
            out[i] = s;
        }
    }
}
static MG buildMG(const ModelG& m) {
    MG mg;
    int side = m.gx;
    int nlev = 0;
    for (int s = side; s >= 1; s >>= 1) ++nlev;
    mg.nlev = nlev;
    mg.sz.resize(nlev);
    mg.nn.resize(nlev);
    for (int k = 0; k < nlev; ++k) { mg.sz[k] = side >> k; mg.nn[k] = mg.sz[k] * mg.sz[k]; }
    mg.Lop.resize(nlev);
    mg.diag.resize(nlev);
    mg.ws.resize(nlev);
    mg.diag[0].assign(mg.nn[0], 1.0);
    for (int k = 0; k < nlev; ++k) {
        mg.ws[k].e.assign(mg.nn[k], 0.0);
        mg.ws[k].r.assign(mg.nn[k], 0.0);
        mg.ws[k].Le.assign(mg.nn[k], 0.0);
        if (k + 1 < nlev) mg.ws[k].rc.assign(mg.nn[k + 1], 0.0);
    }
    mg.rhs0.assign(mg.nn[0], 0.0);
    for (int level = 1; level < nlev; ++level) {
        int nf = mg.nn[level - 1], nc = mg.nn[level];
        int sf = mg.sz[level - 1], sc = mg.sz[level];
        mg.Lop[level].rows.assign(nc, {});
        std::vector<double> ef(nf, 0.0), q(nf, 0.0), rc(nc, 0.0);
        for (int b = 0; b < nc; ++b) {
            std::fill(ef.begin(), ef.end(), 0.0);
            int cx = b % sc, cy = b / sc;
            ef[(2 * cy + 0) * sf + (2 * cx + 0)] += 0.5;
            ef[(2 * cy + 0) * sf + (2 * cx + 1)] += 0.5;
            ef[(2 * cy + 1) * sf + (2 * cx + 0)] += 0.5;
            ef[(2 * cy + 1) * sf + (2 * cx + 1)] += 0.5;
            applyL(m, mg, level - 1, ef, q);
            restrictF(sf, q, sc, rc);
            for (int i = 0; i < nc; ++i)
                if (std::fabs(rc[i]) > 1e-13) mg.Lop[level].rows[i].push_back({b, rc[i]});
        }
        mg.diag[level].assign(nc, 0.0);
        for (int i = 0; i < nc; ++i) {
            double dg = 0.0;
            for (const auto& pr : mg.Lop[level].rows[i]) if (pr.first == i) dg = pr.second;
            mg.diag[level][i] = dg;
        }
    }
    return mg;
}
static void smoothLevel(const ModelG& m, MG& mg, int level, std::vector<double>& e,
                        const std::vector<double>& rhs, double omega, int nu) {
    int n = mg.nn[level];
    for (int it = 0; it < nu; ++it) {
        applyL(m, mg, level, e, mg.ws[level].Le);
        for (int i = 0; i < n; ++i)
            e[i] += omega * (rhs[i] - mg.ws[level].Le[i]) / mg.diag[level][i];
    }
}
static void vcycle(const ModelG& m, MG& mg, int level, const std::vector<double>& rhs,
                   std::vector<double>& e, double omega, int nu) {
    int n = mg.nn[level];
    if (level == mg.nlev - 1) { e[0] = rhs[0] / mg.diag[level][0]; return; }
    for (int i = 0; i < n; ++i) e[i] = 0.0;
    smoothLevel(m, mg, level, e, rhs, omega, nu);
    applyL(m, mg, level, e, mg.ws[level].Le);
    for (int i = 0; i < n; ++i) mg.ws[level].r[i] = rhs[i] - mg.ws[level].Le[i];
    restrictF(mg.sz[level], mg.ws[level].r, mg.sz[level + 1], mg.ws[level].rc);
    vcycle(m, mg, level + 1, mg.ws[level].rc, mg.ws[level + 1].e, omega, nu);
    prolongAdd(mg.sz[level], mg.ws[level + 1].e, e);
    smoothLevel(m, mg, level, e, rhs, omega, nu);
}
static void mgApply(const ModelG& m, MG& mg, std::vector<double>& f, double omega, int nu) {
    residualBuf(m, f, mg.rhs0);
    for (size_t i = 0; i < mg.rhs0.size(); ++i) mg.rhs0[i] = -mg.rhs0[i];
    vcycle(m, mg, 0, mg.rhs0, mg.ws[0].e, omega, nu);
    for (size_t i = 0; i < f.size(); ++i) f[i] += mg.ws[0].e[i];
}

// ---- parametric MC trials ----
static double icG(std::mt19937_64& rng, const ModelG& m, int x0, int y0, long long& coll) {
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
        if (nx == m.gx + 1) return w;
        if (ny == 0 || ny == m.gy + 1) return 0.0;
        x = nx; y = ny;
    }
}
static double dirG(std::mt19937_64& rng, const ModelG& m, int x0, int y0,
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
        else { imp[0] = I[IDXg(x - 1, y, m.gx)]; interior[0] = true; }
        if (x == m.gx) { imp[1] = 1.0; interior[1] = false; }
        else { imp[1] = I[IDXg(x + 1, y, m.gx)]; interior[1] = true; }
        if (y == 1) { imp[2] = 0.0; interior[2] = false; }
        else { imp[2] = I[IDXg(x, y - 1, m.gx)]; interior[2] = true; }
        if (y == m.gy) { imp[3] = 0.0; interior[3] = false; }
        else { imp[3] = I[IDXg(x, y + 1, m.gx)]; interior[3] = true; }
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
        if (nx == m.gx + 1) return w;
        if (ny == 0 || ny == m.gy + 1) return 0.0;
        x = nx; y = ny;
    }
}

int main() {
    volatile double sink = 0.0;
    const double omega = 0.7;
    const int nu = 1;
    const long long H = 50000;
    const std::uint64_t baseSeed = 20261223ULL;
    bool anyFail = false;
    std::string failList;
    auto addFail = [&](const std::string& nm) {
        anyFail = true;
        if (failList.find(nm) == std::string::npos) {
            if (!failList.empty()) failList += ", ";
            failList += nm;
        }
    };
    std::cout << "Exp032: positivity-preserving MG residual correction (32x32) and setup amortization\n";
    std::cout << "omega=" << omega << " nu=" << nu << " H=" << H
              << " baseSeed=" << baseSeed << "\n";
    std::cout << "2D layered + barrier column (x=5/8*gx, b=0.15), source center\n";
    std::cout << std::setprecision(6) << std::fixed;

    auto timeFn = [&](auto fn, int reps) {
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) sink += fn();
        auto t1 = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::micro>(t1 - t0).count() / reps;
    };

    std::vector<int> grids = {16, 32};
    for (int g : grids) {
        ModelG m;
        m.gx = g;
        m.gy = g;
        m.bx = {g * 5 / 8};
        m.b = 0.15;
        int sx = g / 2, sy = g / 2;
        int N = g * g;
        std::vector<double> T = solveDense2(m);
        double tRef = T[IDXg(sx, sy, g)];

        std::vector<double> sYavg(g, 0.0);
        for (int y = 1; y <= g; ++y) {
            double sum = 0.0;
            for (int x = 1; x <= g; ++x) sum += m.s(x, y);
            sYavg[y - 1] = sum / g;
        }
        Basis B = buildBasis(sYavg);
        std::vector<double> I0 = buildField(B, g, g, g);

        // MG build timing + object
        int repsBuild = (g == 16) ? 5 : 2;
        MG mg;
        auto tb0 = std::chrono::steady_clock::now();
        for (int r = 0; r < repsBuild; ++r) mg = buildMG(m);
        auto tb1 = std::chrono::steady_clock::now();
        double setupUs = std::chrono::duration<double, std::micro>(tb1 - tb0).count() / repsBuild;

        // Jacobi scan
        const int maxJ = 256;
        std::vector<double> f = I0, R(N, 0.0);
        std::vector<double> errJ(maxJ + 1, 0.0);
        std::vector<double> jacF1e4;
        for (int s = 1; s <= maxJ; ++s) {
            residualBuf(m, f, R);
            for (int i = 0; i < N; ++i) f[i] -= R[i];
            errJ[s] = maxErr(f, T);
            if (jacF1e4.empty() && errJ[s] < 1e-4) jacF1e4 = f;
        }
        // MG scan: track err, min, nonpos for each cycle; capture fields
        const int maxC = 32;
        std::vector<double> errM(maxC + 1, 0.0), minM(maxC + 1, 0.0);
        std::vector<int> npM(maxC + 1, 0);
        std::vector<std::vector<double>> fieldsM(maxC + 1);
        std::vector<double> mgF1e4;
        f = I0;
        for (int c = 1; c <= maxC; ++c) {
            mgApply(m, mg, f, omega, nu);
            errM[c] = maxErr(f, T);
            minM[c] = minF(f);
            int np = 0;
            for (double v : f) if (v <= 0.0) ++np;
            npM[c] = np;
            fieldsM[c] = f;
            if (mgF1e4.empty() && errM[c] < 1e-4) mgF1e4 = f;
        }

        double jacStepUs = timeFn([&]() {
            residualBuf(m, f, R);
            for (int i = 0; i < N; ++i) f[i] -= R[i];
            return f[0];
        }, 500);
        std::vector<double> fm = I0;
        double mgCycleUs = timeFn([&]() { mgApply(m, mg, fm, omega, nu); return fm[0]; }, 200);
        double ratio = mgCycleUs / jacStepUs;

        int jm3 = -1, jm4 = -1, jm6 = -1, mc3 = -1, mc4 = -1, mc6 = -1;
        for (int s = 1; s <= maxJ; ++s) {
            if (jm3 < 0 && errJ[s] < 1e-3) jm3 = s;
            if (jm4 < 0 && errJ[s] < 1e-4) jm4 = s;
            if (jm6 < 0 && errJ[s] < 1e-6) jm6 = s;
        }
        for (int c = 1; c <= maxC; ++c) {
            if (mc3 < 0 && errM[c] < 1e-3) mc3 = c;
            if (mc4 < 0 && errM[c] < 1e-4) mc4 = c;
            if (mc6 < 0 && errM[c] < 1e-6) mc6 = c;
        }
        // conservative cycles: largest c <= cNeed(1e-4) with strictly positive field
        int cpos = 0;
        for (int c = 1; c <= mc4; ++c)
            if (npM[c] == 0) cpos = c;

        std::cout << "\n=== grid " << g << "x" << g << " (N=" << N << ", T_ref=" << tRef
                  << ") ===\n";
        std::cout << "timing: MG setup=" << setupUs << " us, Jacobi step=" << jacStepUs
                  << " us, V-cycle=" << mgCycleUs << " us (" << ratio << " step units)\n";
        std::cout << "MG per-cycle (c, err, min, nonpos):";
        for (int c = 1; c <= 8 && c <= maxC; ++c)
            std::cout << " [" << c << " " << std::scientific << std::setprecision(2) << errM[c]
                      << " " << minM[c] << std::fixed << " np" << npM[c] << "]";
        std::cout << std::fixed << std::setprecision(6) << "  (cpos=" << cpos << ")\n";

        // ---- positivity repair of mgF1e4 ----
        std::vector<double> mgF = mgF1e4.empty() ? f : mgF1e4;
        double maxMg = maxF(mgF), maxI0 = maxF(I0), minI0 = minF(I0);
        std::vector<std::vector<double>> Ffloor(3);
        double fr[3] = {0.001, 0.01, 0.05};
        for (int k = 0; k < 3; ++k) {
            Ffloor[k] = mgF;
            double flo = fr[k] * maxMg;
            for (int i = 0; i < N; ++i) Ffloor[k][i] = std::max(Ffloor[k][i], flo);
        }
        std::vector<double> e(N), Fdamp(N);
        for (int i = 0; i < N; ++i) e[i] = mgF[i] - I0[i];
        double eps = std::min(0.001 * maxI0, 0.5 * minI0);
        double alpha = 1.0;
        for (int i = 0; i < N; ++i)
            if (e[i] < -1e-300) alpha = std::min(alpha, (I0[i] - eps) / (-e[i]));
        alpha = std::max(0.0, std::min(1.0, alpha));
        for (int i = 0; i < N; ++i) Fdamp[i] = I0[i] + alpha * e[i];
        std::vector<double> Fcpos = (cpos > 0) ? fieldsM[cpos] : I0;
        std::vector<double> jacF = jacF1e4.empty() ? T : jacF1e4;

        auto supportCheck = [&](const std::vector<double>& F) {
            double mnEff = 1e300;
            for (double v : F) mnEff = std::min(mnEff, std::max(v, 0.0));
            return mnEff;
        };
        std::cout << "field diagnostics:\n";
        std::cout << "| field | max|I-T| | minRaw | nonpos | minEff | support |\n";
        std::cout << "|---|---|---|---|---|---|\n";
        struct FC { std::string name; const std::vector<double>* F; };
        std::vector<FC> fcs = {
            {"yavg(I0)", &I0}, {"MG(1e-4)", &mgF}, {"Jacobi(1e-4)", &jacF},
            {"MG-floor0.1%", &Ffloor[0]}, {"MG-floor1%", &Ffloor[1]}, {"MG-floor5%", &Ffloor[2]},
            {"MG-damped(alpha=" + std::to_string(alpha) + ")", &Fdamp},
            {"MG-cpos(c=" + std::to_string(cpos) + ")", &Fcpos},
        };
        for (const FC& fc : fcs) {
            int np = 0;
            for (double v : *fc.F) if (v <= 0.0) ++np;
            double me = supportCheck(*fc.F);
            std::cout << "| " << fc.name << " | " << std::scientific << std::setprecision(3)
                      << maxErr(*fc.F, T) << " | " << minF(*fc.F) << std::fixed
                      << std::setprecision(6) << " | " << np << " | " << std::scientific
                      << std::setprecision(3) << me << std::fixed << " | "
                      << (me > 0.0 ? "OK" : "FAIL") << " |\n";
        }

        // ---- setup amortization ----
        std::cout << "amortization (setup + K * correction time; crossover K where MG total < Jacobi total):\n";
        std::cout << "| target | Jacobi m | Jacobi us/field | MG c | MG us/field | MG total K=1 | crossover K |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";
        int jms[3] = {jm3, jm4, jm6};
        int mcs[3] = {mc3, mc4, mc6};
        double tols[3] = {1e-3, 1e-4, 1e-6};
        for (int ti = 0; ti < 3; ++ti) {
            double jc = jms[ti] * jacStepUs;
            double mc = mcs[ti] * mgCycleUs;
            double cross = (jc > mc) ? (setupUs / (jc - mc)) : -1.0;
            std::cout << "| " << std::scientific << std::setprecision(1) << tols[ti]
                      << std::fixed << std::setprecision(6) << " | " << jms[ti] << " | "
                      << jc << " | " << mcs[ti] << " | " << mc << " | "
                      << (setupUs + mc) << " | " << cross << " |\n";
        }

        // ---- MC at 32x32 ----
        if (g == 32) {
            std::cout << "\n--- MC validation at 32x32 (source 16,16), H=" << H << " ---\n";
            struct Def { std::string name; int kind; const std::vector<double>* I; std::uint64_t seed; };
            std::vector<Def> defs = {
                {"ImplicitCapture", 1, nullptr, baseSeed + 2},
                {"DirBias-yavg", 2, &I0, baseSeed + 20},
                {"DirBias-MG-naive", 2, &mgF, baseSeed + 24},
                {"DirBias-MG-floor0.1%", 2, &Ffloor[0], baseSeed + 30},
                {"DirBias-MG-floor1%", 2, &Ffloor[1], baseSeed + 31},
                {"DirBias-MG-damped", 2, &Fdamp, baseSeed + 33},
                {"DirBias-MG-cpos", 2, &Fcpos, baseSeed + 35},
                {"DirBias-Jacobi(1e-4)", 2, &jacF, baseSeed + 40},
                {"DirBias-exact", 2, &T, baseSeed + 3},
            };
            std::cout << "| method | mean | SE | z | coll/root | us/root | FOM |\n";
            std::cout << "|---|---|---|---|---|---|---|\n";
            for (const Def& d : defs) {
                std::mt19937_64 rng(d.seed);
                long long coll = 0;
                double sum = 0.0, sq = 0.0;
                auto t0 = std::chrono::steady_clock::now();
                for (long long h = 0; h < H; ++h) {
                    double sc = (d.kind == 1) ? icG(rng, m, sx, sy, coll)
                                              : dirG(rng, m, sx, sy, *d.I, 0.0, coll);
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
                if (!ok) addFail(d.name);
                std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                          << " | " << (static_cast<double>(coll) / H) << " | " << usPerRoot
                          << " | " << std::scientific << std::setprecision(3) << fom
                          << std::fixed << std::setprecision(6) << " |"
                          << (ok ? "" : " CHECK FAILED") << "\n";
            }
        }
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (MC |z|<=3): " << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "\nnote: naive MG field at 32x32 has negative nodes -> clamp0 violates support -> expected bias.\n";
    std::cout << "      floor f multiplies max(MG field); damped uses I0+alpha*(MG-I0) with positivity line search;\n";
    std::cout << "      cpos = largest MG cycle count c <= cNeed(1e-4) with strictly positive field\n";
    std::cout << "      (falls back to 0=I0 if none).\n";
    std::cout << "      crossover K = setup / (Jacobi us/field - MG us/field) when J>MG else -1.\n";
    return 0;
}
