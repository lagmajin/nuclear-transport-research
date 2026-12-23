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

static double analogFrom(std::mt19937_64& rng, int x0, int y0, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    while (true) {
        ++coll;
        if (U(rng) < aTrue(x, y)) return 0.0;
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

static double icFrom(std::mt19937_64& rng, int x0, int y0, double w, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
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

static double dirFrom(std::mt19937_64& rng, int x0, int y0, double w,
                      const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    while (true) {
        ++coll;
        w *= sTrue(x, y);
        double imp[4];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
        if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
        if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
        double sumI = imp[0] + imp[1] + imp[2] + imp[3];
        int dir = 3;
        double q = 0.25;
        if (sumI <= 0.0) {
            dir = static_cast<int>(U(rng) * 4.0);
            if (dir > 3) dir = 3;
            q = 0.25;
        } else {
            double r = U(rng) * sumI;
            double cum = 0.0;
            for (int d = 0; d < 4; ++d) {
                cum += imp[d];
                if (r < cum) { dir = d; break; }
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
    Params p;
    std::vector<double> T = solveDenseTrue();

    struct Node { int x, y; };
    std::vector<Node> srcNodes = {{1, 3}, {1, 4}, {1, 5}, {1, 6}};
    int nS = static_cast<int>(srcNodes.size());
    double tSrc = 0.0;
    for (const Node& nd : srcNodes) tSrc += T[IDX(nd.x, nd.y)];
    tSrc /= nS;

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
    std::vector<double> IexpMid(NNODES(), 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            double d = static_cast<double>(GX + 1 - x);
            IexpMid[IDX(x, y)] = std::exp(-kMid * d);
        }
    }

    std::cout << "Exp022: distributed source + non-separable medium (surrogate source+direction bias)\n";
    std::cout << "GX=" << GX << " GY=" << GY << " source x=1,y=3..6 (uniform P=1/4) H="
              << p.histories << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "true medium: layer a(y)=0.20/0.10 + barrier +0.15 at x=5\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_dense at source nodes:";
    for (const Node& nd : srcNodes) std::cout << " " << T[IDX(nd.x, nd.y)];
    std::cout << "\nT_src = " << tSrc << " (dense true-model reference)\n";
    std::cout << "field diagnostics vs true T:\n";
    std::cout << "| field | max|I-T| | avg_src(I) | avg_src/T_src |\n";
    std::cout << "|---|---|---|---|\n";
    struct FC { std::string name; const std::vector<double>* I; };
    std::vector<FC> fcs = {
        {"yavg-K1", &I_yK1}, {"yavg-K3", &I_yK3}, {"yavg-K5", &I_yK5}, {"yavg-K7", &I_yK7},
        {"layer-K5", &I_lK5}, {"exp-kMid", &IexpMid},
    };
    for (const FC& f : fcs) {
        double md = 0.0;
        for (int i = 0; i < NNODES(); ++i)
            md = std::max(md, std::fabs((*f.I)[i] - T[i]));
        double avg = 0.0;
        for (const Node& nd : srcNodes) avg += (*f.I)[IDX(nd.x, nd.y)];
        avg /= nS;
        std::cout << "| " << f.name << " | "
                  << std::scientific << std::setprecision(3) << md
                  << std::fixed << std::setprecision(6) << " | " << avg
                  << " | " << (avg / tSrc) << " |\n";
    }
    std::cout << "\n";

    struct SrcBias { std::vector<double> Ii, cum; double norm; };
    auto makeSrcBias = [&](const std::vector<double>& I) {
        SrcBias sb;
        sb.Ii.resize(nS);
        sb.cum.resize(nS);
        sb.norm = 0.0;
        for (int i = 0; i < nS; ++i) sb.norm += I[IDX(srcNodes[i].x, srcNodes[i].y)];
        double c = 0.0;
        for (int i = 0; i < nS; ++i) {
            sb.Ii[i] = I[IDX(srcNodes[i].x, srcNodes[i].y)];
            c += sb.Ii[i] / sb.norm;
            sb.cum[i] = c;
        }
        return sb;
    };
    SrcBias sbExact = makeSrcBias(T);
    SrcBias sbY1 = makeSrcBias(I_yK1);
    SrcBias sbY3 = makeSrcBias(I_yK3);
    SrcBias sbY5 = makeSrcBias(I_yK5);
    SrcBias sbY7 = makeSrcBias(I_yK7);
    SrcBias sbL5 = makeSrcBias(I_lK5);
    SrcBias sbExp = makeSrcBias(IexpMid);

    // kind: 0 analog, 1 ic, 2 SB+DB exact, 3..6 SB+DB yavg K1/3/5/7,
    //       7 SB+DB layer-K5, 8 DirBias-only yavg-K5, 9 SourceBias-only yavg-K5,
    //       10 SB+DB expMid
    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"SB+DB-exact", 2, p.baseSeed + 3},
        {"SB+DB-yavg-K1", 3, p.baseSeed + 20},
        {"SB+DB-yavg-K3", 4, p.baseSeed + 21},
        {"SB+DB-yavg-K5", 5, p.baseSeed + 22},
        {"SB+DB-yavg-K7", 6, p.baseSeed + 23},
        {"SB+DB-layer-K5", 7, p.baseSeed + 24},
        {"DirBias-yavg-K5", 8, p.baseSeed + 25},
        {"SourceBias-yavg-K5", 9, p.baseSeed + 26},
        {"SB+DB-expMid", 10, p.baseSeed + 27},
    };

    std::vector<Result> results;
    std::cout << "| method | mean | SE | z | coll/root | us/root | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        long long coll = 0;
        double sum = 0.0, sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            double u = U(rng);
            int sidx = 0;
            double w0 = 1.0;
            const SrcBias* sb = nullptr;
            const std::vector<double>* field = nullptr;
            bool useSB = false, useDir = false;

            switch (d.kind) {
                case 0: break;
                case 1: break;
                case 2: sb = &sbExact; field = &T; useSB = true; useDir = true; break;
                case 3: sb = &sbY1; field = &I_yK1; useSB = true; useDir = true; break;
                case 4: sb = &sbY3; field = &I_yK3; useSB = true; useDir = true; break;
                case 5: sb = &sbY5; field = &I_yK5; useSB = true; useDir = true; break;
                case 6: sb = &sbY7; field = &I_yK7; useSB = true; useDir = true; break;
                case 7: sb = &sbL5; field = &I_lK5; useSB = true; useDir = true; break;
                case 8: field = &I_yK5; useDir = true; break;
                case 9: sb = &sbY5; useSB = true; break;
                default: sb = &sbExp; field = &IexpMid; useSB = true; useDir = true; break;
            }

            if (useSB) {
                for (int i = 0; i < nS; ++i) {
                    if (u < sb->cum[i]) { sidx = i; break; }
                    sidx = i;
                }
                double pi = 1.0 / nS;
                double qi = sb->Ii[sidx] / sb->norm;
                w0 = pi / qi;
            } else {
                sidx = static_cast<int>(u * nS);
                if (sidx >= nS) sidx = nS - 1;
            }
            int x0 = srcNodes[sidx].x, y0 = srcNodes[sidx].y;

            double sc;
            if (d.kind == 0) sc = analogFrom(rng, x0, y0, coll);
            else if (useDir) sc = dirFrom(rng, x0, y0, w0, *field, coll);
            else sc = icFrom(rng, x0, y0, w0, coll);

            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tSrc;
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
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_src=" << tSrc
                  << " se=" << r.se << " z=" << r.z << " -> "
                  << (ok ? "OK" : "CHECK FAILED") << "\n";
    }
    std::cout << "\nnote: MC runs on the TRUE non-separable medium (a(y)+barrier at x=5).\n";
    std::cout << "      Fields are separable surrogates (yavg = x-average s, layer = ignore barrier),\n";
    std::cout << "      used for both source bias q_i∝I(src_i) (w0=P_i/q_i) and direction bias 0.25/q.\n";
    std::cout << "      With I = T_dense (SB+DB-exact), w0*T_i = T_src -> zero variance (SE=0, FOM=inf).\n";
    std::cout << "      All methods are unbiased (B) for any I.\n";
    return 0;
}
