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

struct Model3 {
    int gx, gy, gz;
    int bx;
    double b;
    double a(int x, int y, int /*z*/) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y, int z) const { return 1.0 - a(x, y, z); }
};
static int IDX3(int x, int y, int z, int gx, int gy) {
    return ((z - 1) * gy + (y - 1)) * gx + (x - 1);
}

static std::vector<double> solveDense3(const Model3& m) {
    int N = m.gx * m.gy * m.gz;
    std::vector<double> A(static_cast<size_t>(N) * N, 0.0);
    std::vector<double> b(N, 0.0);
    auto at = [&](int i, int j) -> double& {
        return A[static_cast<size_t>(i) * N + j];
    };
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                int i = IDX3(x, y, z, m.gx, m.gy);
                double si = m.s(x, y, z);
                at(i, i) = 1.0;
                if (x > 1) at(i, IDX3(x - 1, y, z, m.gx, m.gy)) -= si / 6.0;
                if (x == m.gx) b[i] += si / 6.0;
                else at(i, IDX3(x + 1, y, z, m.gx, m.gy)) -= si / 6.0;
                if (y > 1) at(i, IDX3(x, y - 1, z, m.gx, m.gy)) -= si / 6.0;
                if (y < m.gy) at(i, IDX3(x, y + 1, z, m.gx, m.gy)) -= si / 6.0;
                if (z > 1) at(i, IDX3(x, y, z - 1, m.gx, m.gy)) -= si / 6.0;
                if (z < m.gz) at(i, IDX3(x, y, z + 1, m.gx, m.gy)) -= si / 6.0;
            }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(at(col, col));
        for (int r = col + 1; r < N; ++r) {
            double v = std::fabs(at(r, col));
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) {
            for (int c = col; c < N; ++c) std::swap(at(piv, c), at(col, c));
            std::swap(b[piv], b[col]);
        }
        double diag = at(col, col);
        if (std::fabs(diag) < 1e-15) continue;
        for (int r = col + 1; r < N; ++r) {
            double factor = at(r, col) / diag;
            if (factor == 0.0) continue;
            for (int c = col; c < N; ++c) at(r, c) -= factor * at(col, c);
            b[r] -= factor * b[col];
        }
    }
    std::vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < N; ++j) sum -= at(i, j) * x[j];
        if (std::fabs(at(i, i)) > 1e-15) x[i] = sum / at(i, i);
    }
    return x;
}
static void residualBuf3(const Model3& m, const std::vector<double>& f,
                         std::vector<double>& R) {
    int gx = m.gx, gy = m.gy, gz = m.gz;
    for (int z0 = 0; z0 < gz; ++z0)
        for (int y0 = 0; y0 < gy; ++y0)
            for (int x0 = 0; x0 < gx; ++x0) {
                int i = (z0 * gy + y0) * gx + x0;
                double sum = 0.0;
                if (x0 > 0) sum += f[(z0 * gy + y0) * gx + (x0 - 1)];
                if (x0 < gx - 1) sum += f[(z0 * gy + y0) * gx + (x0 + 1)];
                if (y0 > 0) sum += f[(z0 * gy + (y0 - 1)) * gx + x0];
                if (y0 < gy - 1) sum += f[(z0 * gy + (y0 + 1)) * gx + x0];
                if (z0 > 0) sum += f[((z0 - 1) * gy + y0) * gx + x0];
                if (z0 < gz - 1) sum += f[((z0 + 1) * gy + y0) * gx + x0];
                double si = m.s(x0 + 1, y0 + 1, z0 + 1);
                double Lf = f[i] - (si / 6.0) * sum;
                double bi = (x0 == gx - 1) ? (si / 6.0) : 0.0;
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
static Sample icSample3(std::mt19937_64& rng, const Model3& m, int x0, int y0, int z0,
                        long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0, z = z0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y, z);
        int dir = static_cast<int>(U(rng) * 6.0);
        if (dir > 5) dir = 5;
        int nx = x, ny = y, nz = z;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else if (dir == 3) ny = y + 1;
        else if (dir == 4) nz = z - 1;
        else nz = z + 1;
        if (nx == 0 || ny == 0 || ny == m.gy + 1 || nz == 0 || nz == m.gz + 1)
            return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny; z = nz;
    }
}
static Sample dirClampSample3(std::mt19937_64& rng, const Model3& m, int x0, int y0, int z0,
                              const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0, z = z0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y, z);
        double imp[6];
        if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX3(x - 1, y, z, m.gx, m.gy)];
        if (x == m.gx) imp[1] = 1.0; else imp[1] = I[IDX3(x + 1, y, z, m.gx, m.gy)];
        if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX3(x, y - 1, z, m.gx, m.gy)];
        if (y == m.gy) imp[3] = 0.0; else imp[3] = I[IDX3(x, y + 1, z, m.gx, m.gy)];
        if (z == 1) imp[4] = 0.0; else imp[4] = I[IDX3(x, y, z - 1, m.gx, m.gy)];
        if (z == m.gz) imp[5] = 0.0; else imp[5] = I[IDX3(x, y, z + 1, m.gx, m.gy)];
        double sumI = 0.0;
        for (int d = 0; d < 6; ++d) {
            if (imp[d] < 0.0) imp[d] = 0.0;
            sumI += imp[d];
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
            for (int d = 0; d < 6; ++d) {
                cum += imp[d];
                if (r < cum) { dir = d; break; }
            }
            q = imp[dir] / sumI;
            if (q < 1e-12) q = 1e-12;
            if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
        }
        w *= (1.0 / 6.0) / q;
        int nx = x, ny = y, nz = z;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else if (dir == 3) ny = y + 1;
        else if (dir == 4) nz = z - 1;
        else nz = z + 1;
        if (nx == 0 || ny == 0 || ny == m.gy + 1 || nz == 0 || nz == m.gz + 1)
            return {0.0, w};
        if (nx == m.gx + 1) return {w, w};
        x = nx; y = ny; z = nz;
    }
}
static double supportMinQ3(const Model3& m, const std::vector<double>& I) {
    double minQ = 1e300;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                double imp[6];
                bool req[6];
                if (x == 1) { imp[0] = 0.0; req[0] = false; }
                else { imp[0] = std::max(I[IDX3(x - 1, y, z, m.gx, m.gy)], 0.0); req[0] = true; }
                if (x == m.gx) { imp[1] = 1.0; req[1] = true; }
                else { imp[1] = std::max(I[IDX3(x + 1, y, z, m.gx, m.gy)], 0.0); req[1] = true; }
                if (y == 1) { imp[2] = 0.0; req[2] = false; }
                else { imp[2] = std::max(I[IDX3(x, y - 1, z, m.gx, m.gy)], 0.0); req[2] = true; }
                if (y == m.gy) { imp[3] = 0.0; req[3] = false; }
                else { imp[3] = std::max(I[IDX3(x, y + 1, z, m.gx, m.gy)], 0.0); req[3] = true; }
                if (z == 1) { imp[4] = 0.0; req[4] = false; }
                else { imp[4] = std::max(I[IDX3(x, y, z - 1, m.gx, m.gy)], 0.0); req[4] = true; }
                if (z == m.gz) { imp[5] = 0.0; req[5] = false; }
                else { imp[5] = std::max(I[IDX3(x, y, z + 1, m.gx, m.gy)], 0.0); req[5] = true; }
                double sumPos = 0.0;
                for (int d = 0; d < 6; ++d) sumPos += imp[d];
                for (int d = 0; d < 6; ++d) {
                    if (!req[d]) continue;
                    double q = (sumPos > 0.0) ? imp[d] / sumPos : (1.0 / 6.0);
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

    std::cout << "Exp038: 3D nonseparable zero-start Jacobi residual correction vs dense exact\n";
    std::cout << "S=" << S << " seeds x H=" << H << " (pooled " << (S * H)
              << "), baseSeed=" << baseSeed << "\n";
    std::cout << "16x16x16 (N=4096), layered a(y)+barrier slab x=10 (b=0.15), source (8,8,8)\n";
    std::cout << "zero start f^0=0: f^m=sum_{j<m} K^j b >=0; strict positivity for m>=m_pos.\n";
    std::cout << std::setprecision(6) << std::fixed;

    const int g = 16;
    Model3 m;
    m.gx = g; m.gy = g; m.gz = g;
    m.bx = g * 5 / 8;
    m.b = 0.15;
    int sx = g / 2, sy = g / 2, sz = g / 2;
    int N = g * g * g;

    auto td0 = std::chrono::steady_clock::now();
    std::vector<double> T = solveDense3(m);
    auto td1 = std::chrono::steady_clock::now();
    double denseUs = std::chrono::duration<double, std::micro>(td1 - td0).count();
    double tRef = T[IDX3(sx, sy, sz, g, g)];
    std::cout << "T_ref=" << std::scientific << std::setprecision(6) << tRef
              << std::fixed << ", dense setup=" << denseUs << " us\n";

    const int maxM = 500;
    const double tols[4] = {1e-4, 1e-6, 1e-10, 1e-14};
    int mNeed[4] = {-1, -1, -1, -1};
    std::vector<std::vector<double>> Fneed(4);
    int mPos = -1, lastPreM = -1;
    double minAtPos = 0.0;
    std::vector<double> Fpos, Fpre;
    bool allPosAfter = true;
    double minAfter = 1e300;
    {
        std::vector<double> f(N, 0.0), R(N, 0.0);
        for (int s = 1; s <= maxM; ++s) {
            residualBuf3(m, f, R);
            for (int i = 0; i < N; ++i) f[i] -= R[i];
            double err = maxErr(f, T);
            double mn = minF(f);
            int np = 0;
            for (double v : f) if (v <= 0.0) ++np;
            if (np > 0) { lastPreM = s; Fpre = f; }
            if (np == 0 && mPos < 0) { mPos = s; Fpos = f; minAtPos = mn; }
            if (mPos > 0) {
                if (np > 0) allPosAfter = false;
                minAfter = std::min(minAfter, mn);
            }
            for (int ti = 0; ti < 4; ++ti)
                if (mNeed[ti] < 0 && err < tols[ti]) { mNeed[ti] = s; Fneed[ti] = f; }
        }
    }
    std::vector<double> ft(N, 0.0), Rt(N, 0.0);
    double jacStepUs = timeFn([&]() {
        residualBuf3(m, ft, Rt);
        for (int i = 0; i < N; ++i) ft[i] -= Rt[i];
        return ft[0];
    }, 300);

    std::cout << "\nzero-start positivity: m_pos=" << mPos
              << " (min=" << std::scientific << std::setprecision(3) << minAtPos
              << "), all m>=m_pos positive=" << (allPosAfter ? "yes" : "no")
              << ", min over m>=m_pos=" << minAfter << std::fixed << "\n";
    if (lastPreM > 0) {
        std::cout << "pre-wave m=" << lastPreM << ": nonpos>0, support minQ="
                  << std::scientific << std::setprecision(3)
                  << (Fpre.empty() ? 0.0 : supportMinQ3(m, Fpre)) << std::fixed
                  << " (support FAIL expected before wave covers grid)\n";
    }
    std::cout << "thresholds zero-start: m(1e-4)=" << mNeed[0] << ", m(1e-6)=" << mNeed[1]
              << ", m(1e-10)=" << mNeed[2] << ", m(1e-14)=" << mNeed[3] << "\n";
    std::cout << "timing: Jacobi step=" << jacStepUs << " us, dense setup=" << denseUs
              << " us\n";

    int mAdm[4] = {-1, -1, -1, -1};
    const std::vector<double>* Fadm[4] = {nullptr, nullptr, nullptr, nullptr};
    for (int ti = 0; ti < 4; ++ti) {
        if (mNeed[ti] < 0) continue;
        if (mNeed[ti] < mPos) { mAdm[ti] = mPos; Fadm[ti] = &Fpos; }
        else { mAdm[ti] = mNeed[ti]; Fadm[ti] = &Fneed[ti]; }
    }
    if (mNeed[0] > 0 && mNeed[0] < mPos) {
        std::cout << "note: raw m(1e-4)=" << mNeed[0] << " < m_pos=" << mPos
                  << " has zero nodes (support FAIL); use admissible m=" << mAdm[0]
                  << "\n";
    }

    std::cout << "\nzero-start selected fields (3D, N=" << N << "):\n";
    std::cout << "| m | max|I-T| | minRaw | min q (support) | support |\n";
    std::cout << "|---|---|---|---|---|\n";
    auto printField = [&](int mm, const std::vector<double>& F, double err) {
        double mq = supportMinQ3(m, F);
        std::cout << "| " << mm << " | " << std::scientific << std::setprecision(3)
                  << err << " | " << minF(F) << std::fixed << " | "
                  << std::scientific << std::setprecision(3) << mq << std::fixed << " | "
                  << (mq > 0.0 ? "OK" : "FAIL") << " |\n";
    };
    if (mPos > 0) printField(mPos, Fpos, maxErr(Fpos, T));
    for (int ti = 0; ti < 4; ++ti)
        if (mAdm[ti] > 0 && mAdm[ti] != mPos)
            printField(mAdm[ti], *Fadm[ti], maxErr(*Fadm[ti], T));

    std::cout << "\nsetup cost (zero-start admissible m*step vs dense exact):\n";
    std::cout << "| tol | m zero | zero setup us | dense setup us | dense/zero |\n";
    std::cout << "|---|---|---|---|---|\n";
    for (int ti = 0; ti < 4; ++ti) {
        if (mAdm[ti] < 0) continue;
        double zs = mAdm[ti] * jacStepUs;
        std::cout << "| " << std::scientific << std::setprecision(1) << tols[ti]
                  << std::fixed << std::setprecision(6) << " | " << mAdm[ti] << " | "
                  << zs << " | " << denseUs << " | " << denseUs / zs << " |\n";
    }

    struct Variant { std::string name; int kind; const std::vector<double>* I; double setupUs; };
    std::vector<Variant> vars;
    vars.push_back({"ImplicitCapture", 0, nullptr, 0.0});
    const char* nms[4] = {"1e-4", "1e-6", "1e-10", "1e-14"};
    for (int ti = 0; ti < 4; ++ti) {
        if (mAdm[ti] > 0) {
            std::string nm = std::string("DirBias-zero(m=") + std::to_string(mAdm[ti]) +
                             "," + nms[ti] + ")";
            vars.push_back({nm, 1, Fadm[ti], mAdm[ti] * jacStepUs});
        }
    }
    vars.push_back({"DirBias-exact", 1, &T, denseUs});

    struct Row {
        std::string name;
        double mean, se, z, zmin, zmax, collroot, usroot, fom, topshare;
        double q50, q90, q99, q999, qmax;
        double setupUs, t1e2, t1e3, t1e4, hn4;
        bool ok, zerovar;
    };
    std::vector<Row> rows;
    std::cout << "\n=== MC validation 16x16x16, S=" << S << " seeds x H=" << H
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
                if (v.kind == 0) sp = icSample3(rng, m, sx, sy, sz, coll);
                else sp = dirClampSample3(rng, m, sx, sy, sz, *v.I, coll);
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
    std::cout << "\nnote: 3D 6-direction model. zero-start f^m=sum_{j<m}K^j b >=0;\n";
    std::cout << "      support q>0 only for m>=m_pos (wave from x=gx face covers grid).\n";
    return 0;
}
