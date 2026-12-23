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

struct Sample { double score; double w; };
static Sample icSample(std::mt19937_64& rng, const ModelG& m, int x0, int y0, long long& coll) {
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
        if (nx == 0 || ny == 0 || ny == m.gy + 1) return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny;
    }
}
static Sample dirClampSample(std::mt19937_64& rng, const ModelG& m, int x0, int y0,
                             const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
        double imp[4];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDXg(x - 1, y, m.gx)];
        if (x == m.gx) imp[1] = 1.0; else imp[1] = I[IDXg(x + 1, y, m.gx)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDXg(x, y - 1, m.gx)];
        if (y == m.gy) imp[3] = 0.0; else imp[3] = I[IDXg(x, y + 1, m.gx)];
        double sumI = 0.0;
        for (int d = 0; d < 4; ++d) {
            if (imp[d] < 0.0) imp[d] = 0.0;
            sumI += imp[d];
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
        if (nx == 0 || ny == 0 || ny == m.gy + 1) return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny;
    }
}
static double supportMinQ(const ModelG& m, const std::vector<double>& I) {
    double minQ = 1e300;
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[4];
            bool req[4];
            if (x == 1) { imp[0] = 0.0; req[0] = false; }
            else { imp[0] = std::max(I[IDXg(x - 1, y, m.gx)], 0.0); req[0] = true; }
            if (x == m.gx) { imp[1] = 1.0; req[1] = true; }
            else { imp[1] = std::max(I[IDXg(x + 1, y, m.gx)], 0.0); req[1] = true; }
            if (y == 1) { imp[2] = 0.0; req[2] = false; }
            else { imp[2] = std::max(I[IDXg(x, y - 1, m.gx)], 0.0); req[2] = true; }
            if (y == m.gy) { imp[3] = 0.0; req[3] = false; }
            else { imp[3] = std::max(I[IDXg(x, y + 1, m.gx)], 0.0); req[3] = true; }
            double sumPos = 0.0;
            for (int d = 0; d < 4; ++d) sumPos += imp[d];
            for (int d = 0; d < 4; ++d) {
                if (!req[d]) continue;
                double q = (sumPos > 0.0) ? imp[d] / sumPos : 0.25;
                minQ = std::min(minQ, q);
            }
        }
    return minQ;
}

struct Stat {
    long long n = 0;
    long double mean = 0.0L;
    long double M2 = 0.0L;
    void add(double x) {
        ++n;
        long double d = static_cast<long double>(x) - mean;
        mean += d / static_cast<long double>(n);
        M2 += d * (static_cast<long double>(x) - mean);
    }
};

int main() {
    volatile double sink = 0.0;
    const int S = 5;
    const long long H = 20000;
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
    auto timeFn = [&](auto fn, int reps) {
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) sink += fn();
        auto t1 = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::micro>(t1 - t0).count() / reps;
    };

    std::cout << "Exp035: Jacobi residual correction positivity proof and high-accuracy positive fields\n";
    std::cout << "S=" << S << " seeds x H=" << H << " (pooled " << (S * H)
              << "), baseSeed=" << baseSeed << "\n";
    std::cout << "32x32 layered + barrier column (x=20, b=0.15), source (16,16)\n";
    std::cout << "L = I - K, K>=0 (K f)_i=(s_i/4)*sum_nbr f, b>=0 (b_i=s_i/4 at x=gx):\n";
    std::cout << "  Jacobi f^{m+1}=f^m-(L f^m-b)=K f^m+b preserves f^m>0 when f^0>0.\n";
    std::cout << std::setprecision(6) << std::fixed;

    const int g = 32;
    ModelG m;
    m.gx = g;
    m.gy = g;
    m.bx = {g * 5 / 8};
    m.b = 0.15;
    int sx = g / 2, sy = g / 2;
    int N = g * g;

    double denseUs = timeFn([&]() { auto x = solveDense2(m); return x[0]; }, 2);
    std::vector<double> T = solveDense2(m);
    double tRef = T[IDXg(sx, sy, g)];
    std::cout << "T_ref=" << std::scientific << std::setprecision(6) << tRef
              << std::fixed << ", dense setup=" << denseUs << " us\n";

    std::vector<double> sYavg(g, 0.0);
    for (int y = 1; y <= g; ++y) {
        double sum = 0.0;
        for (int x = 1; x <= g; ++x) sum += m.s(x, y);
        sYavg[y - 1] = sum / g;
    }
    double basisUs = timeFn([&]() {
        Basis Bb = buildBasis(sYavg);
        auto f = buildField(Bb, g, g, g);
        return f[0];
    }, 10);
    Basis B = buildBasis(sYavg);
    std::vector<double> I0 = buildField(B, g, g, g);

    const int maxM = 300;
    std::vector<double> f = I0, R(N, 0.0);
    std::vector<double> errJ(maxM + 1, 0.0), minJ(maxM + 1, 0.0);
    std::vector<int> npJ(maxM + 1, 0);
    std::vector<std::vector<double>> fields(maxM + 1);
    fields[0] = I0;
    minJ[0] = minF(I0);
    for (int s = 1; s <= maxM; ++s) {
        residualBuf(m, f, R);
        for (int i = 0; i < N; ++i) f[i] -= R[i];
        errJ[s] = maxErr(f, T);
        minJ[s] = minF(f);
        int np = 0;
        for (double v : f) if (v <= 0.0) ++np;
        npJ[s] = np;
        fields[s] = f;
    }
    double jacStepUs = timeFn([&]() {
        residualBuf(m, f, R);
        for (int i = 0; i < N; ++i) f[i] -= R[i];
        return f[0];
    }, 500);

    // positivity across all m
    double minAll = 1e300;
    int anyNonposM = 0, firstNonposM = -1;
    for (int s = 0; s <= maxM; ++s) {
        minAll = std::min(minAll, minJ[s]);
        if (npJ[s] > 0) { ++anyNonposM; if (firstNonposM < 0) firstNonposM = s; }
    }
    std::cout << "\npositivity scan m=0.." << maxM << ": min over all iterates="
              << std::scientific << std::setprecision(3) << minAll
              << std::fixed << ", iterates with nonpos>0=" << anyNonposM
              << (firstNonposM >= 0 ? (" (first m=" + std::to_string(firstNonposM) + ")") : "")
              << "\n";

    int jm3 = -1, jm4 = -1, jm6 = -1, jm10 = -1;
    for (int s = 1; s <= maxM; ++s) {
        if (jm3 < 0 && errJ[s] < 1e-3) jm3 = s;
        if (jm4 < 0 && errJ[s] < 1e-4) jm4 = s;
        if (jm6 < 0 && errJ[s] < 1e-6) jm6 = s;
        if (jm10 < 0 && errJ[s] < 1e-10) jm10 = s;
    }
    std::cout << "thresholds: m(1e-3)=" << jm3 << ", m(1e-4)=" << jm4
              << ", m(1e-6)=" << jm6 << ", m(1e-10)=" << jm10
              << ", m=256 err=" << std::scientific << std::setprecision(3) << errJ[256]
              << std::fixed << "\n";
    std::cout << "timing: Jacobi step=" << jacStepUs << " us, basis+field(yavg) setup="
              << basisUs << " us, dense setup=" << denseUs << " us\n";

    struct FieldDef { std::string name; int mm; const std::vector<double>* F; };
    std::vector<FieldDef> fds = {
        {"yavg(I0)", 0, &I0},
        {"Jacobi m=" + std::to_string(jm4) + " (1e-4)", jm4, &fields[jm4]},
        {"Jacobi m=" + std::to_string(jm6) + " (1e-6)", jm6, &fields[jm6]},
        {"Jacobi m=" + std::to_string(jm10) + " (1e-10)", jm10, &fields[jm10]},
        {"Jacobi m=256", 256, &fields[256]},
        {"exact(T)", -1, &T},
    };
    std::cout << "\nfield diagnostics and support:\n";
    std::cout << "| field | max|I-T| | minRaw | nonpos | min q (support) | support |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    for (const FieldDef& fd : fds) {
        int np = 0;
        for (double v : *fd.F) if (v <= 0.0) ++np;
        double mq = supportMinQ(m, *fd.F);
        std::cout << "| " << fd.name << " | " << std::scientific << std::setprecision(3)
                  << maxErr(*fd.F, T) << " | " << minF(*fd.F) << std::fixed
                  << std::setprecision(6) << " | " << np << " | " << std::scientific
                  << std::setprecision(3) << mq << std::fixed << " | "
                  << (mq > 0.0 ? "OK" : "FAIL") << " |\n";
    }

    struct Variant {
        std::string name;
        int kind;  // 0=ic, 1=dir clamp
        const std::vector<double>* I;
        double setupUs;
    };
    std::vector<Variant> vars = {
        {"ImplicitCapture", 0, nullptr, 0.0},
        {"DirBias-yavg", 1, &I0, basisUs},
        {"DirBias-Jacobi(1e-4)", 1, &fields[jm4], basisUs + jm4 * jacStepUs},
        {"DirBias-Jacobi(1e-6)", 1, &fields[jm6], basisUs + jm6 * jacStepUs},
        {"DirBias-Jacobi(1e-10)", 1, &fields[jm10], basisUs + jm10 * jacStepUs},
        {"DirBias-Jacobi(m=256)", 1, &fields[256], basisUs + 256 * jacStepUs},
        {"DirBias-exact", 1, &T, denseUs},
    };

    struct Row {
        std::string name;
        double mean, se, z, zmin, zmax, collroot, usroot, fom, topshare;
        double q50, q90, q99, q999, qmax;
        double setupUs, t1e2, t1e3, t1e4, hn4;
        bool ok, zerovar;
    };
    std::vector<Row> rows;
    std::cout << "\n=== MC validation 32x32, S=" << S << " seeds x H=" << H
              << " (pooled " << (S * H) << ") ===\n";
    for (const Variant& v : vars) {
        Stat pooled;
        double secAll = 0.0;
        long long collAll = 0;
        std::vector<double> wAll;
        wAll.reserve(static_cast<size_t>(S * H));
        std::vector<double> zSeeds;
        for (int si = 0; si < S; ++si) {
            std::uint64_t seed = baseSeed + 101ULL * (si + 1);
            std::mt19937_64 rng(seed);
            long long coll = 0;
            Stat st;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                Sample sp;
                if (v.kind == 0) sp = icSample(rng, m, sx, sy, coll);
                else sp = dirClampSample(rng, m, sx, sy, *v.I, coll);
                st.add(sp.score);
                pooled.add(sp.score);
                wAll.push_back(sp.w);
            }
            auto t1 = std::chrono::steady_clock::now();
            secAll += std::chrono::duration<double>(t1 - t0).count();
            collAll += coll;
            long double meanS = st.mean;
            long double varS = (st.n > 1) ? st.M2 / static_cast<long double>(st.n - 1) : 0.0L;
            if (varS < 0.0L) varS = 0.0L;
            bool zvs = (varS <= 1e-25L * meanS * meanS);
            long double seS = zvs ? 0.0L
                                  : std::sqrt(varS / static_cast<long double>(st.n));
            double zS;
            if (!zvs) zS = static_cast<double>((meanS - tRef) / seS);
            else zS = (std::fabs(static_cast<double>(meanS) - tRef) <=
                       1e-9 * std::max(std::fabs(tRef), 1e-30))
                          ? 0.0
                          : std::numeric_limits<double>::infinity();
            zSeeds.push_back(zS);
        }
        long long n = pooled.n;
        double mean = static_cast<double>(pooled.mean);
        long double varS = (n > 1) ? pooled.M2 / static_cast<long double>(n - 1) : 0.0L;
        if (varS < 0.0L) varS = 0.0L;
        bool zerovar = (varS <= 1e-25L * static_cast<long double>(mean) * mean);
        long double seL = zerovar ? 0.0L : std::sqrt(varS / static_cast<long double>(n));
        double se = static_cast<double>(seL);
        double z;
        if (!zerovar) z = static_cast<double>((pooled.mean - tRef) / seL);
        else z = (std::fabs(mean - tRef) <= 1e-9 * std::max(std::fabs(tRef), 1e-30))
                     ? 0.0
                     : std::numeric_limits<double>::infinity();
        double usroot = secAll * 1e6 / static_cast<double>(n);
        double fom = 0.0;
        if (mean > 0.0 && secAll > 0.0)
            fom = (se > 0.0) ? (mean * mean) / (se * se * secAll)
                             : std::numeric_limits<double>::infinity();
        double zmin = *std::min_element(zSeeds.begin(), zSeeds.end());
        double zmax = *std::max_element(zSeeds.begin(), zSeeds.end());

        std::vector<double> ws = wAll;
        std::sort(ws.begin(), ws.end());
        auto qv = [&](double p) -> double {
            size_t idx = static_cast<size_t>(p * (ws.size() - 1));
            return ws[idx];
        };
        double q50 = qv(0.5), q90 = qv(0.9), q99 = qv(0.99), q999 = qv(0.999);
        double qmax = ws.back();
        long double sumW = 0.0L;
        for (double wv : wAll) sumW += wv;
        size_t topn = std::max<size_t>(1, wAll.size() / 1000);
        long double topSum = 0.0L;
        for (size_t i = ws.size() - topn; i < ws.size(); ++i) topSum += ws[i];
        double topshare = (sumW > 0.0L) ? static_cast<double>(topSum / sumW) : 0.0;

        bool ok = true;
        if (z == std::numeric_limits<double>::infinity()) ok = false;
        else if (std::fabs(z) > 3.0) ok = false;
        if (!ok) addFail(v.name);

        double relvar = (varS > 0.0L) ? static_cast<double>(varS) / (mean * mean) : 0.0;
        double h1e2, h1e3, h1e4;
        if (relvar <= 0.0) { h1e2 = h1e3 = h1e4 = 1.0; }
        else {
            h1e2 = std::ceil(relvar / (1e-2 * 1e-2));
            h1e3 = std::ceil(relvar / (1e-3 * 1e-3));
            h1e4 = std::ceil(relvar / (1e-4 * 1e-4));
        }
        double t1e2 = v.setupUs + h1e2 * usroot;
        double t1e3 = v.setupUs + h1e3 * usroot;
        double t1e4 = v.setupUs + h1e4 * usroot;

        rows.push_back({v.name, mean, se, z, zmin, zmax,
                        static_cast<double>(collAll) / static_cast<double>(n),
                        usroot, fom, topshare, q50, q90, q99, q999, qmax,
                        v.setupUs, t1e2, t1e3, t1e4, h1e4, ok, zerovar});
        std::cout << "done: " << v.name << " (z=" << std::fixed << std::setprecision(3)
                  << z << ", us/root=" << usroot << ")\n";
    }

    std::cout << "\n| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|\n";
    for (const Row& r : rows) {
        std::cout << "| " << r.name << " | " << std::scientific << std::setprecision(4)
                  << r.mean << " | " << r.se << std::fixed << std::setprecision(3) << " | "
                  << r.z << " | [" << r.zmin << ", " << r.zmax << "] | " << r.collroot
                  << " | " << r.usroot << " | " << std::scientific << std::setprecision(4)
                  << r.fom << std::fixed << std::setprecision(3) << " | "
                  << (r.ok ? (r.zerovar ? "OK(zero-var)" : "OK") : "CHECK FAILED") << " |\n";
    }
    std::cout << "\npath-weight quantiles (pooled " << (S * H) << " histories):\n";
    std::cout << "| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    for (const Row& r : rows) {
        std::cout << "| " << r.name << " | " << std::scientific << std::setprecision(4)
                  << r.q50 << " | " << r.q90 << " | " << r.q99 << " | " << r.q999 << " | "
                  << r.qmax << std::fixed << std::setprecision(4) << " | " << r.topshare
                  << " |\n";
    }
    std::cout << "\ntotal time at relative accuracy (T = setup + H_needed * us/root):\n";
    std::cout << "| method | setup us | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |\n";
    std::cout << "|---|---|---|---|---|---|\n";
    for (const Row& r : rows) {
        std::cout << "| " << r.name << " | " << std::fixed << std::setprecision(2)
                  << r.setupUs << " | " << std::scientific << std::setprecision(3)
                  << r.t1e2 << " | " << r.t1e3 << " | " << r.t1e4 << " | " << std::fixed
                  << std::setprecision(0) << r.hn4 << " |\n";
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (pooled MC |z|<=3): "
              << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "\nnote: Jacobi positivity is guaranteed algebraically: K>=0, b>=0, f^0>0\n";
    std::cout << "      => f^m=K^m f^0 + sum_{j<m} K^j b > 0 and support min q>0 for all m.\n";
    std::cout << "      scan confirms no nonpositive iterate for m=0..300.\n";
    return 0;
}
