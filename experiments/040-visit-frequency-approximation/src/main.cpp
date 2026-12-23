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
    int bx;
    double b;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

static std::vector<double> solveLinear(int N, std::vector<double> A, std::vector<double> b) {
    auto at = [&](int i, int j) -> double& {
        return A[static_cast<size_t>(i) * N + j];
    };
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

static std::vector<double> ranksOf(const std::vector<double>& x) {
    int n = static_cast<int>(x.size());
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return x[a] < x[b]; });
    std::vector<double> r(n, 0.0);
    int i = 0;
    while (i < n) {
        int j = i;
        while (j + 1 < n && x[idx[j + 1]] == x[idx[i]]) ++j;
        double rk = 0.5 * (i + j) + 1.0;
        for (int k = i; k <= j; ++k) r[idx[k]] = rk;
        i = j + 1;
    }
    return r;
}
static double pearson(const std::vector<double>& x, const std::vector<double>& y) {
    int n = static_cast<int>(x.size());
    if (n < 2) return 0.0;
    double mx = 0.0, my = 0.0;
    for (int i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double sxx = 0.0, syy = 0.0, sxy = 0.0;
    for (int i = 0; i < n; ++i) {
        double dx = x[i] - mx, dy = y[i] - my;
        sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
    }
    if (sxx <= 0.0 || syy <= 0.0) return 0.0;
    return sxy / std::sqrt(sxx * syy);
}
static double spearman(const std::vector<double>& x, const std::vector<double>& y) {
    return pearson(ranksOf(x), ranksOf(y));
}

int main() {
    volatile double sink = 0.0;
    const int g = 32;
    const int S = 5;
    const long long H = 10000;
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

    std::cout << "Exp040: cheap Neumann approximation of visit frequency v for m3 (Issue #2 follow-up)\n";
    std::cout << "32x32 layered + barrier, S=" << S << " seeds x H=" << H
              << " = pooled " << (S * H) << " per field, baseSeed=" << baseSeed << "\n";
    std::cout << "v_K = sum_{j=0..K} (K^T)^j e_src; m3K = sum vK|r|/(vK.b), m1K = max|r|/(vK.b).\n";
    std::cout << "compare relErr(vK,v), vK.b/T_ref, Spearman/Pearson vs log10(relvar), cost ratio.\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Config { std::string name; int bx; double b; };
    std::vector<Config> configs = {
        {"A(x=20,b=0.15)", 20, 0.15},
        {"B(x=12,b=0.20)", 12, 0.20},
        {"C(x=24,b=0.10)", 24, 0.10},
    };

    std::vector<double> pooledM1, pooledM2, pooledM3, pooledM3s, pooledLogVar;
    const int nKs = 7;
    const int Ks[7] = {5, 10, 20, 40, 80, 160, 320};
    std::vector<std::vector<double>> pooledM1K(nKs), pooledM3K(nKs);
    auto logv = [](const std::vector<double>& a) {
        std::vector<double> b;
        b.reserve(a.size());
        for (double x : a) b.push_back(std::log10(std::max(x, 1e-300)));
        return b;
    };
    const std::vector<int> ms = {32, 49, 66, 91, 139, 165};
    double tSum = 0.0;
    for (const Config& cfg : configs) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = cfg.bx; m.b = cfg.b;
        int sx = g / 2, sy = g / 2;
        int N = g * g;
        // dense T and visits
        std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
        auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = IDXg(x, y, g);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                if (x > 1) atT(i, IDXg(x - 1, y, g)) -= si / 4.0;
                if (x == g) bvec[i] += si / 4.0;
                else atT(i, IDXg(x + 1, y, g)) -= si / 4.0;
                if (y > 1) atT(i, IDXg(x, y - 1, g)) -= si / 4.0;
                if (y < g) atT(i, IDXg(x, y + 1, g)) -= si / 4.0;
            }
        auto td0 = std::chrono::steady_clock::now();
        std::vector<double> T = solveLinear(N, AT, bvec);
        auto td1 = std::chrono::steady_clock::now();
        double denseUs = std::chrono::duration<double, std::micro>(td1 - td0).count();
        tSum += denseUs;
        double tRef = T[IDXg(sx, sy, g)];

        // visits: (I - K^T) v = e_src
        std::vector<double> AV(static_cast<size_t>(N) * N, 0.0), esrc(N, 0.0);
        auto atV = [&](int i, int j) -> double& { return AV[static_cast<size_t>(i) * N + j]; };
        for (int i = 0; i < N; ++i) atV(i, i) = 1.0;
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int j = IDXg(x, y, g);
                double sj = m.s(x, y) / 4.0;
                if (x > 1) atV(IDXg(x - 1, y, g), j) -= sj;
                if (x < g) atV(IDXg(x + 1, y, g), j) -= sj;
                if (y > 1) atV(IDXg(x, y - 1, g), j) -= sj;
                if (y < g) atV(IDXg(x, y + 1, g), j) -= sj;
            }
        esrc[IDXg(sx, sy, g)] = 1.0;
        std::vector<double> v = solveLinear(N, AV, esrc);
        double vb = 0.0, vT = 0.0;
        for (int i = 0; i < N; ++i) { vb += v[i] * bvec[i]; vT += v[i] * T[i]; }
        std::cout << "\n=== config " << cfg.name << " ===\n";
        std::cout << "T_ref=" << std::scientific << std::setprecision(5) << tRef
                  << std::fixed << ", denseUs=" << denseUs
                  << ", v.b=" << std::scientific << std::setprecision(5) << vb
                  << " (diff " << (vb - tRef) << "), v.T=" << vT << std::fixed << "\n";

        // Neumann approximation v_K = sum_{j=0..K} (K^T)^j e_src
        std::vector<std::vector<double>> vK(nKs, std::vector<double>(N, 0.0));
        std::vector<double> vKdotb(nKs, 0.0), vKerr(nKs, 0.0), costRatio(nKs, 0.0);
        auto applyKT = [&](const std::vector<double>& w, std::vector<double>& out) {
            for (int i = 0; i < N; ++i) out[i] = 0.0;
            for (int y = 1; y <= g; ++y)
                for (int x = 1; x <= g; ++x) {
                    int j = IDXg(x, y, g);
                    double sj = m.s(x, y) / 4.0;
                    if (x > 1) out[IDXg(x - 1, y, g)] += sj * w[j];
                    if (x < g) out[IDXg(x + 1, y, g)] += sj * w[j];
                    if (y > 1) out[IDXg(x, y - 1, g)] += sj * w[j];
                    if (y < g) out[IDXg(x, y + 1, g)] += sj * w[j];
                }
        };
        {
            std::vector<double> term = esrc, accum = esrc, nxt(N, 0.0);
            double vmax = 0.0;
            for (double vv : v) vmax = std::max(vmax, std::fabs(vv));
            int ki = 0;
            for (int k = 1; k <= Ks[nKs - 1]; ++k) {
                applyKT(term, nxt);
                term = nxt;
                for (int i = 0; i < N; ++i) accum[i] += term[i];
                while (ki < nKs && k == Ks[ki]) {
                    vK[ki] = accum;
                    double err = 0.0, dotb = 0.0;
                    for (int i = 0; i < N; ++i) {
                        err = std::max(err, std::fabs(vK[ki][i] - v[i]));
                        dotb += vK[ki][i] * bvec[i];
                    }
                    vKerr[ki] = (vmax > 0.0) ? err / vmax : 0.0;
                    vKdotb[ki] = dotb;
                    ++ki;
                }
            }
            auto tk0 = std::chrono::steady_clock::now();
            for (int r = 0; r < 100; ++r) applyKT(term, nxt);
            auto tk1 = std::chrono::steady_clock::now();
            double ktUs = std::chrono::duration<double, std::micro>(tk1 - tk0).count() / 100.0;
            for (int kj = 0; kj < nKs; ++kj)
                costRatio[kj] = (Ks[kj] * ktUs) / denseUs;
            std::cout << "Neumann v_K: ktUs=" << ktUs << ", cost K*ktUs/dense = ";
            for (int kj = 0; kj < nKs; ++kj) {
                if (kj) std::cout << ", ";
                std::cout << "K=" << Ks[kj] << ":" << std::scientific
                          << std::setprecision(2) << costRatio[kj] << std::fixed;
            }
            std::cout << "\n";
        }
        std::vector<std::vector<double>> cfgM1K(nKs), cfgM3K(nKs);
        std::vector<double> cfgLogVarK;

        // fields
        std::vector<std::vector<double>> fields;
        std::vector<std::string> fnames;
        fields.push_back(std::vector<double>(N, 1.0));
        fnames.push_back("const(1)");
        std::vector<double> lin(N, 0.0);
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) lin[IDXg(x, y, g)] = static_cast<double>(x) / (g + 1);
        fields.push_back(lin);
        fnames.push_back("linear(x/(gx+1))");
        {
            std::vector<double> f(N, 0.0), R(N, 0.0);
            for (int s = 1; s <= 200; ++s) {
                residualBuf(m, f, R);
                for (int i = 0; i < N; ++i) f[i] -= R[i];
                for (int mm : ms) {
                    if (s == mm) {
                        fields.push_back(f);
                        fnames.push_back("zero(m=" + std::to_string(mm) + ")");
                    }
                }
            }
        }
        fields.push_back(T);
        fnames.push_back("exact");

        struct Row {
            std::string name;
            double maxErrR, minRaw, minQ, m1, m2, m3, m3s, relvar, mn, se, z, fom;
            bool zerovar, ok;
        };
        std::vector<Row> rows;
        std::vector<double> res(N, 0.0);
        double delta = 1e-9;
        for (size_t fi = 0; fi < fields.size(); ++fi) {
            const std::vector<double>& F = fields[fi];
            residualBuf(m, F, res);
            double maxAbsR = 0.0, maxRelR = 0.0, vabs = 0.0, vtot = 0.0;
            double vbLocal = 0.0;
            for (int i = 0; i < N; ++i) {
                double ar = std::fabs(res[i]);
                maxAbsR = std::max(maxAbsR, ar);
                double den = std::max(std::fabs(F[i]), delta);
                maxRelR = std::max(maxRelR, ar / den);
                vabs += v[i] * ar;
                vtot += v[i] * res[i];
                vbLocal += v[i] * bvec[i];
            }
            double m1 = maxAbsR / std::fabs(tRef);
            double m2 = maxRelR;
            double m3 = (vbLocal > 0.0) ? vabs / vbLocal : 0.0;
            double m3s = (vbLocal > 0.0) ? std::fabs(vtot) / vbLocal : 0.0;
            std::vector<double> m1K(nKs), m3K(nKs);
            for (int ki = 0; ki < nKs; ++ki) {
                double vabsK = 0.0;
                for (int i = 0; i < N; ++i) vabsK += vK[ki][i] * std::fabs(res[i]);
                double vkb = vKdotb[ki];
                m3K[ki] = (vkb > 0.0) ? vabsK / vkb : 0.0;
                m1K[ki] = (vkb > 0.0) ? maxAbsR / vkb : 0.0;
            }

            // MC
            Stat pooled;
            double secAll = 0.0;
            std::vector<double> zSeeds;
            for (int si = 0; si < S; ++si) {
                std::uint64_t seed = baseSeed + 101ULL * (si + 1);
                std::mt19937_64 rng(seed);
                long long coll = 0;
                Stat st;
                auto t0 = std::chrono::steady_clock::now();
                for (long long h = 0; h < H; ++h) {
                    Sample sp = dirClampSample(rng, m, sx, sy, F, coll);
                    st.add(sp.score);
                    pooled.add(sp.score);
                }
                auto t1 = std::chrono::steady_clock::now();
                secAll += std::chrono::duration<double>(t1 - t0).count();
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
            double relvar = (varS > 0.0L) ? static_cast<double>(varS) / (mean * mean) : 0.0;
            double fom = 0.0;
            if (mean > 0.0 && secAll > 0.0)
                fom = (se > 0.0) ? (mean * mean) / (se * se * secAll)
                                 : std::numeric_limits<double>::infinity();
            bool ok = (z != std::numeric_limits<double>::infinity()) && (std::fabs(z) <= 3.0);
            if (!ok) addFail(cfg.name + ":" + fnames[fi]);
            double mq = supportMinQ(m, F);
            rows.push_back({fnames[fi], maxErr(F, T), minF(F), mq, m1, m2, m3, m3s,
                            relvar, mean, se, z, fom, zerovar, ok});
            if (!zerovar) {
                pooledM1.push_back(m1);
                pooledM2.push_back(m2);
                pooledM3.push_back(m3);
                pooledM3s.push_back(m3s);
                pooledLogVar.push_back(std::log10(std::max(relvar, 1e-300)));
                cfgLogVarK.push_back(std::log10(std::max(relvar, 1e-300)));
                for (int ki = 0; ki < nKs; ++ki) {
                    cfgM1K[ki].push_back(m1K[ki]);
                    cfgM3K[ki].push_back(m3K[ki]);
                    pooledM1K[ki].push_back(m1K[ki]);
                    pooledM3K[ki].push_back(m3K[ki]);
                }
            }
        }

        std::cout << "| field | max|I-T| | minRaw | minQ | m1=maxR/T | m2=relR | m3=v|r|/vb | m3s=srcErr | relvar | z | FOM | check |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|---|---|---|\n";
        for (const Row& r : rows) {
            std::cout << "| " << r.name << " | " << std::scientific << std::setprecision(3)
                      << r.maxErrR << " | " << r.minRaw << " | " << r.minQ << " | "
                      << r.m1 << " | " << r.m2 << " | " << r.m3 << " | " << r.m3s << " | "
                      << r.relvar << std::fixed << std::setprecision(3) << " | " << r.z
                      << " | " << std::scientific << std::setprecision(3) << r.fom
                      << std::fixed << " | "
                      << (r.ok ? (r.zerovar ? "OK(zero-var)" : "OK") : "CHECK FAILED") << " |\n";
        }

        // correlations per config (exclude exact/zerovar)
        std::vector<double> lv, l1, l2, l3, l3s;
        for (const Row& r : rows) {
            if (r.zerovar) continue;
            lv.push_back(std::log10(std::max(r.relvar, 1e-300)));
            l1.push_back(std::log10(std::max(r.m1, 1e-300)));
            l2.push_back(std::log10(std::max(r.m2, 1e-300)));
            l3.push_back(std::log10(std::max(r.m3, 1e-300)));
            l3s.push_back(std::log10(std::max(r.m3s, 1e-300)));
        }
        std::cout << "Spearman(log10(relvar) vs metric) for config " << cfg.name << ":\n";
        std::cout << "| metric | Spearman | Pearson(log10) |\n|---|---|---|\n";
        std::cout << "| m1=maxR/T | " << spearman(l1, lv) << " | " << pearson(l1, lv) << " |\n";
        std::cout << "| m2=relR | " << spearman(l2, lv) << " | " << pearson(l2, lv) << " |\n";
        std::cout << "| m3=v|r|/vb | " << spearman(l3, lv) << " | " << pearson(l3, lv) << " |\n";
        std::cout << "| m3s=srcErr | " << spearman(l3s, lv) << " | " << pearson(l3s, lv) << " |\n";
        std::cout << "v_K approximation for config " << cfg.name << ":\n";
        std::cout << "| K | relErrV | vK.b/Tref | m1K Spearman | m1K Pearson | m3K Spearman | m3K Pearson | cost K*kt/dense |\n";
        std::cout << "|---|---|---|---|---|---|---|---|\n";
        for (int ki = 0; ki < nKs; ++ki) {
            auto l1k = logv(cfgM1K[ki]);
            auto l3k = logv(cfgM3K[ki]);
            std::cout << "| " << Ks[ki] << " | " << std::scientific << std::setprecision(3)
                      << vKerr[ki] << " | " << vKdotb[ki] / tRef << std::fixed << " | "
                      << spearman(l1k, cfgLogVarK) << " | " << pearson(l1k, cfgLogVarK)
                      << " | " << spearman(l3k, cfgLogVarK) << " | "
                      << pearson(l3k, cfgLogVarK) << " | " << std::scientific
                      << std::setprecision(2) << costRatio[ki] << std::fixed << " |\n";
        }
    }

    std::vector<double> l1 = logv(pooledM1), l2 = logv(pooledM2), l3 = logv(pooledM3);
    std::vector<double> l3s = logv(pooledM3s);
    std::cout << "\n=== pooled across all configs (n=" << pooledLogVar.size()
              << " non-zero-variance fields) ===\n";
    std::cout << "| metric | Spearman | Pearson(log10) |\n|---|---|---|\n";
    std::cout << "| m1=maxR/T | " << spearman(l1, pooledLogVar) << " | "
              << pearson(l1, pooledLogVar) << " |\n";
    std::cout << "| m2=relR | " << spearman(l2, pooledLogVar) << " | "
              << pearson(l2, pooledLogVar) << " |\n";
    std::cout << "| m3=v|r|/vb | " << spearman(l3, pooledLogVar) << " | "
              << pearson(l3, pooledLogVar) << " |\n";
    std::cout << "| m3s=srcErr | " << spearman(l3s, pooledLogVar) << " | "
              << pearson(l3s, pooledLogVar) << " |\n";
    std::cout << "\npooled v_K approximation correlations (n=" << pooledLogVar.size() << "):\n";
    std::cout << "| K | m1K Spearman | m1K Pearson | m3K Spearman | m3K Pearson |\n";
    std::cout << "|---|---|---|---|---|\n";
    for (int ki = 0; ki < nKs; ++ki) {
        auto l1k = logv(pooledM1K[ki]);
        auto l3k = logv(pooledM3K[ki]);
        std::cout << "| " << Ks[ki] << " | " << spearman(l1k, pooledLogVar) << " | "
                  << pearson(l1k, pooledLogVar) << " | " << spearman(l3k, pooledLogVar)
                  << " | " << pearson(l3k, pooledLogVar) << " |\n";
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nchecks (pooled MC |z|<=3): "
              << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "dense total solve time (3 configs)=" << tSum << " us\n";
    std::cout << "\nnote: Exp040 tests cheap Neumann approximation v_K of visit frequency v for m3/m1.\n";
    std::cout << "      v exact solves L^T v=e_src; v_K avoids dense solve (cost K*ktUs).\n";
    std::cout << "      vK.b = vK^T b approximates T_ref; used to normalize m1K/m3K.\n";
    return 0;
}
