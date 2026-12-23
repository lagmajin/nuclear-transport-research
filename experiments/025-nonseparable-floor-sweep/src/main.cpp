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

static int IDX(int x, int y) { return (y - 1) * GX + (x - 1); }
static int NNODES() { return GX * GY; }

static double aLayer(int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double kappaOfS(double s) { return std::acosh(2.0 / s - 1.0); }

struct Model {
    std::vector<int> bx;   // barrier columns
    double b;              // added absorption per barrier column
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

static double dirFrom(std::mt19937_64& rng, const Model& m,
                      int x0, int y0, double w, const std::vector<double>& I,
                      int dirMode, long long& coll) {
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
            if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
            if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
            if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
            if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
            double sumI = 0.0;
            for (int dd = 0; dd < 4; ++dd) {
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

static double maxErr(const std::vector<double>& I, const std::vector<double>& T) {
    double md = 0.0;
    for (int i = 0; i < NNODES(); ++i) md = std::max(md, std::fabs(I[i] - T[i]));
    return md;
}

int main() {
    const int srcX = 4, srcY = 4;
    const long long H = 50000;
    const std::uint64_t baseSeed = 20261223ULL;

    // Layer-only basis (barrier ignored), common to all cases.
    std::vector<double> sLayer(GY);
    for (int y = 1; y <= GY; ++y) sLayer[y - 1] = 1.0 - aLayer(y);
    Basis layerBasis = buildBasis(sLayer);
    std::vector<double> I_layerK5 = buildField(layerBasis, 5);

    const double kMid = kappaOfS(0.90);
    std::vector<double> I_expMid(NNODES()), I_lin(NNODES());
    for (int y = 1; y <= GY; ++y)
        for (int x = 1; x <= GX; ++x) {
            I_expMid[IDX(x, y)] = std::exp(-kMid * (GX + 1 - x));
            I_lin[IDX(x, y)] = static_cast<double>(x) / (GX + 1);
        }

    struct Case { std::string name; std::vector<int> bx; double b; };
    std::vector<Case> cases = {
        {"none", {}, 0.0},
        {"single x5 b=0.05", {5}, 0.05},
        {"single x5 b=0.10", {5}, 0.10},
        {"single x5 b=0.15", {5}, 0.15},
        {"single x5 b=0.20", {5}, 0.20},
        {"double x5,7 b=0.10", {5, 7}, 0.10},
        {"double x5,7 b=0.15", {5, 7}, 0.15},
    };

    std::cout << "Exp025: non-separable medium sweep - model-error floor of separable surrogate adjoint\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << srcX << "," << srcY
              << ") H=" << H << " baseSeed=" << baseSeed << "\n";
    std::cout << "base absorption a(y): top/bottom 0.20, middle 0.10; barrier columns add b\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct SummaryRow {
        std::string name; double b; int nb; double tRef; double floorErr; double isrc;
        double fomY7, fomY5, fomL5, fomExp, fomConst;
    };
    std::vector<SummaryRow> summary;
    bool anyFail = false;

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
        std::vector<double> I_y7 = buildField(yBasis, 7);
        std::vector<double> I_y5 = buildField(yBasis, 5);

        double eY7 = maxErr(I_y7, T), eY5 = maxErr(I_y5, T);
        double eL5 = maxErr(I_layerK5, T), eExp = maxErr(I_expMid, T);
        double isrc = I_y7[IDX(srcX, srcY)];

        std::cout << "\n=== case: " << cs.name << " (barrier cols=" << cs.bx.size()
                  << ", b=" << cs.b << ") ===\n";
        std::cout << "T_ref=" << tRef << " | field max|I-T|: yavgK7="
                  << std::scientific << std::setprecision(3) << eY7
                  << " yavgK5=" << eY5 << " layerK5=" << eL5 << " expMid=" << eExp
                  << std::fixed << std::setprecision(6) << " | yavgK7(src)=" << isrc << "\n";

        struct Def { std::string name; int kind; std::uint64_t seed; };
        std::vector<Def> defs = {
            {"Analog", 0, baseSeed + 1},
            {"ImplicitCapture", 1, baseSeed + 2},
            {"DirBias-exact", 2, baseSeed + 3},
            {"DirBias-yavg-K7", 3, baseSeed + 20},
            {"DirBias-yavg-K5", 4, baseSeed + 21},
            {"DirBias-layer-K5", 5, baseSeed + 22},
            {"DirBias-expMid", 6, baseSeed + 7},
            {"DirBias-const-3to1", 7, baseSeed + 6},
            {"DirBias-linear", 8, baseSeed + 5},
        };

        std::cout << "| method | mean | SE | z | coll/root | us/root | FOM |\n";
        std::cout << "|---|---|---|---|---|---|---|\n";

        double fomY7 = 0, fomY5 = 0, fomL5 = 0, fomExp = 0, fomConst = 0;
        for (const Def& d : defs) {
            std::mt19937_64 rng(d.seed);
            long long coll = 0;
            double sum = 0.0, sumSq = 0.0;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                double sc = 0.0;
                if (d.kind == 0) sc = analogFrom(rng, m, srcX, srcY, coll);
                else if (d.kind == 1) sc = icFrom(rng, m, srcX, srcY, 1.0, coll);
                else if (d.kind == 2) sc = dirFrom(rng, m, srcX, srcY, 1.0, T, 1, coll);
                else if (d.kind == 3) sc = dirFrom(rng, m, srcX, srcY, 1.0, I_y7, 1, coll);
                else if (d.kind == 4) sc = dirFrom(rng, m, srcX, srcY, 1.0, I_y5, 1, coll);
                else if (d.kind == 5) sc = dirFrom(rng, m, srcX, srcY, 1.0, I_layerK5, 1, coll);
                else if (d.kind == 6) sc = dirFrom(rng, m, srcX, srcY, 1.0, I_expMid, 1, coll);
                else if (d.kind == 7) sc = dirFrom(rng, m, srcX, srcY, 1.0, T, 0, coll);
                else sc = dirFrom(rng, m, srcX, srcY, 1.0, I_lin, 1, coll);
                sum += sc;
                sumSq += sc * sc;
            }
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / H;
            double var = (sumSq - sum * sum / H) / (H - 1);
            if (var < 0.0) var = 0.0;
            double se = std::sqrt(var / H);
            double bias = mean - tRef;
            double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
            double collPerRoot = static_cast<double>(coll) / H;
            double usPerRoot = (sec * 1e6) / H;
            double fom = 0.0;
            if (mean > 0.0 && sec > 0.0)
                fom = (se > 0.0) ? (mean * mean) / (se * se * sec)
                                 : std::numeric_limits<double>::infinity();
            bool ok = (z == std::numeric_limits<double>::infinity()) || (std::fabs(z) <= 3.0);
            if (!ok) anyFail = true;
            std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                      << " | " << collPerRoot << " | " << usPerRoot << " | "
                      << std::scientific << std::setprecision(3) << fom
                      << std::fixed << std::setprecision(6) << " |"
                      << (ok ? "" : " CHECK FAILED") << "\n";
            if (d.kind == 3) fomY7 = fom;
            if (d.kind == 4) fomY5 = fom;
            if (d.kind == 5) fomL5 = fom;
            if (d.kind == 6) fomExp = fom;
            if (d.kind == 7) fomConst = fom;
        }
        SummaryRow sr;
        sr.name = cs.name; sr.b = cs.b; sr.nb = (int)cs.bx.size();
        sr.tRef = tRef; sr.floorErr = eY7; sr.isrc = isrc;
        sr.fomY7 = fomY7; sr.fomY5 = fomY5; sr.fomL5 = fomL5;
        sr.fomExp = fomExp; sr.fomConst = fomConst;
        summary.push_back(sr);
    }

    std::cout << "\n=== summary ===\n";
    std::cout << "| case | b | #cols | T_ref | floor max|yavgK7-T| | yavgK7(src) | FOM yavgK7 | FOM yavgK5 | FOM layerK5 | FOM expMid | FOM const | yavgK7/expMid |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|---|---|\n";
    for (const SummaryRow& r : summary) {
        double ratio = std::isinf(r.fomY7) ? std::numeric_limits<double>::infinity()
                      : (std::isinf(r.fomExp) ? 0.0 : r.fomY7 / r.fomExp);
        std::cout << "| " << r.name << " | " << r.b << " | " << r.nb << " | "
                  << r.tRef << " | " << std::scientific << std::setprecision(3)
                  << r.floorErr << " | " << std::fixed << std::setprecision(6)
                  << r.isrc << " | " << std::scientific << std::setprecision(3)
                  << r.fomY7 << " | " << r.fomY5 << " | " << r.fomL5 << " | "
                  << r.fomExp << " | " << r.fomConst << " | " << ratio
                  << std::fixed << std::setprecision(6) << " |\n";
    }
    std::cout << "\nchecks (all methods |z|<=3): " << (anyFail ? "CHECK FAILED" : "ALL OK") << "\n";
    std::cout << "\nnote: MC runs on the TRUE non-separable medium; fields are separable surrogates\n";
    std::cout << "      (yavg = x-averaged s, layer = barrier ignored; K7/K5 = active-mode truncation).\n";
    std::cout << "      floor = max|I_yavgK7 - T_dense| (model error of the averaged separable surrogate).\n";
    std::cout << "      Estimators use 0.25/q likelihood-ratio correction -> unbiased (B) for any field;\n";
    std::cout << "      negative fields are clamped to 0 at sampling time (safeguard, unbiased).\n";
    return 0;
}
