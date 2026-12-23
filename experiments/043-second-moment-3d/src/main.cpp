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

static std::vector<double> solveLinear(int N, std::vector<double> A, std::vector<double> b) {
    auto at = [&](int i, int j) -> double& { return A[static_cast<size_t>(i) * N + j]; };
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

struct Sample { double score; double w; };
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
    const int g = 16;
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

    std::cout << "Exp043: second-moment finite-variance check for 3D 16x16x16 zero-start fields\n";
    std::cout << "3D 6-direction model, barrier x=10(b=0.15), S=" << S << " x H=" << H
              << " = pooled " << (S * H) << "/field\n";
    std::cout << "u = M2 u + rhs; M2[i][j] = sum_d (s_i/6)^2 / q_d(i); finite iff rho(M2)<1.\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model3 m;
    m.gx = g; m.gy = g; m.gz = g;
    m.bx = 10;
    m.b = 0.15;
    int sx = g / 2, sy = g / 2, sz = g / 2;
    int N = g * g * g;

    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int z = 1; z <= g; ++z)
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = IDX3(x, y, z, g, g);
                double si = m.s(x, y, z);
                atT(i, i) = 1.0;
                if (x > 1) atT(i, IDX3(x - 1, y, z, g, g)) -= si / 6.0;
                if (x == g) bvec[i] += si / 6.0;
                else atT(i, IDX3(x + 1, y, z, g, g)) -= si / 6.0;
                if (y > 1) atT(i, IDX3(x, y - 1, z, g, g)) -= si / 6.0;
                if (y < g) atT(i, IDX3(x, y + 1, z, g, g)) -= si / 6.0;
                if (z > 1) atT(i, IDX3(x, y, z - 1, g, g)) -= si / 6.0;
                if (z < g) atT(i, IDX3(x, y, z + 1, g, g)) -= si / 6.0;
            }
    auto td0 = std::chrono::steady_clock::now();
    std::vector<double> T = solveLinear(N, AT, bvec);
    auto td1 = std::chrono::steady_clock::now();
    double denseUs = std::chrono::duration<double, std::micro>(td1 - td0).count();
    double tRef = T[IDX3(sx, sy, sz, g, g)];
    std::cout << "T_ref=" << std::scientific << std::setprecision(5) << tRef
              << std::fixed << ", dense solve=" << denseUs << " us\n";

    std::vector<std::vector<double>> fields;
    std::vector<std::string> fnames;
    fields.push_back(std::vector<double>(N, 1.0));
    fnames.push_back("const(1)");
    std::vector<double> lin(N, 0.0);
    for (int z = 1; z <= g; ++z)
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) lin[IDX3(x, y, z, g, g)] = static_cast<double>(x) / (g + 1);
    fields.push_back(lin);
    fnames.push_back("linear");
    const std::vector<int> ms = {49, 60, 79, 100, 140, 205};
    {
        std::vector<double> f(N, 0.0), R(N, 0.0);
        for (int s = 1; s <= 210; ++s) {
            residualBuf3(m, f, R);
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

    std::cout << "| field | minQ | rho(M2) | var_theory | sd_theory | sd_MC | sd_MC/sd_th | relvar_MC | z | check |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|\n";
    int totalFields = 0, finiteFields = 0, divergentFields = 0;
    double maxRelDiffFinite = 0.0;
    for (size_t fi = 0; fi < fields.size(); ++fi) {
        ++totalFields;
        const std::vector<double>& F = fields[fi];
        double mq = supportMinQ3(m, F);
        std::vector<std::vector<std::pair<int, double>>> rows(N);
        std::vector<double> rhs(N, 0.0);
        for (int z = 1; z <= g; ++z)
            for (int y = 1; y <= g; ++y)
                for (int x = 1; x <= g; ++x) {
                    int i = IDX3(x, y, z, g, g);
                    double imp[6];
                    if (x == 1) imp[0] = 0.0; else imp[0] = std::max(F[IDX3(x - 1, y, z, g, g)], 0.0);
                    if (x == g) imp[1] = 1.0; else imp[1] = std::max(F[IDX3(x + 1, y, z, g, g)], 0.0);
                    if (y == 1) imp[2] = 0.0; else imp[2] = std::max(F[IDX3(x, y - 1, z, g, g)], 0.0);
                    if (y == g) imp[3] = 0.0; else imp[3] = std::max(F[IDX3(x, y + 1, z, g, g)], 0.0);
                    if (z == 1) imp[4] = 0.0; else imp[4] = std::max(F[IDX3(x, y, z - 1, g, g)], 0.0);
                    if (z == g) imp[5] = 0.0; else imp[5] = std::max(F[IDX3(x, y, z + 1, g, g)], 0.0);
                    double sumI = 0.0;
                    for (int d = 0; d < 6; ++d) sumI += imp[d];
                    double q[6];
                    if (sumI > 0.0) {
                        for (int d = 0; d < 6; ++d) q[d] = imp[d] / sumI;
                    } else {
                        for (int d = 0; d < 6; ++d) q[d] = 1.0 / 6.0;
                    }
                    double si = m.s(x, y, z);
                    double fac = si / 6.0;
                    for (int d = 0; d < 6; ++d) {
                        if (q[d] <= 0.0) continue;
                        double coeff = (fac * fac) / q[d];
                        if (d == 0) {
                            if (x > 1) rows[i].push_back({IDX3(x - 1, y, z, g, g), coeff});
                        } else if (d == 1) {
                            if (x == g) rhs[i] += coeff;
                            else rows[i].push_back({IDX3(x + 1, y, z, g, g), coeff});
                        } else if (d == 2) {
                            if (y > 1) rows[i].push_back({IDX3(x, y - 1, z, g, g), coeff});
                        } else if (d == 3) {
                            if (y < g) rows[i].push_back({IDX3(x, y + 1, z, g, g), coeff});
                        } else if (d == 4) {
                            if (z > 1) rows[i].push_back({IDX3(x, y, z - 1, g, g), coeff});
                        } else {
                            if (z < g) rows[i].push_back({IDX3(x, y, z + 1, g, g), coeff});
                        }
                    }
                }
        std::vector<double> xpv(N, 1.0), ypv(N, 0.0);
        double rho = 0.0;
        for (int it = 0; it < 5000; ++it) {
            double maxv = 0.0;
            for (int i = 0; i < N; ++i) {
                double s = 0.0;
                for (const auto& pr : rows[i]) s += pr.second * xpv[pr.first];
                ypv[i] = s;
                maxv = std::max(maxv, std::fabs(s));
            }
            if (maxv <= 1e-300) { rho = 0.0; break; }
            rho = maxv;
            for (int i = 0; i < N; ++i) xpv[i] = ypv[i] / maxv;
        }
        bool divergent = (rho >= 1.0 - 1e-12);
        double varTh = std::numeric_limits<double>::infinity();
        double sdTh = std::numeric_limits<double>::infinity();
        if (!divergent) {
            std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
            for (int i = 0; i < N; ++i) {
                A2[static_cast<size_t>(i) * N + i] = 1.0;
                for (const auto& pr : rows[i])
                    A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
            }
            std::vector<double> u = solveLinear(N, A2, rhs);
            double usrc = u[IDX3(sx, sy, sz, g, g)];
            varTh = usrc - tRef * tRef;
            if (varTh < 0.0) varTh = 0.0;
            sdTh = std::sqrt(varTh);
            ++finiteFields;
        } else {
            ++divergentFields;
        }
        Stat pooled;
        std::vector<double> zSeeds;
        for (int si = 0; si < S; ++si) {
            std::uint64_t seed = baseSeed + 101ULL * (si + 1);
            std::mt19937_64 rng(seed);
            long long coll = 0;
            Stat st;
            for (long long h = 0; h < H; ++h) {
                Sample sp = dirClampSample3(rng, m, sx, sy, sz, F, coll);
                st.add(sp.score);
                pooled.add(sp.score);
            }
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
        double z;
        if (!zerovar) z = static_cast<double>((pooled.mean - tRef) / seL);
        else z = (std::fabs(mean - tRef) <= 1e-9 * std::max(std::fabs(tRef), 1e-30))
                     ? 0.0
                     : std::numeric_limits<double>::infinity();
        bool ok = (z != std::numeric_limits<double>::infinity()) && (std::fabs(z) <= 3.0);
        if (!ok) addFail(fnames[fi]);
        double sdMc = zerovar ? 0.0 : std::sqrt(static_cast<double>(varS));
        double relvar = (varS > 0.0L) ? static_cast<double>(varS) / (mean * mean) : 0.0;
        double ratio = (divergent) ? std::numeric_limits<double>::infinity()
                                   : ((sdTh > 0.0) ? sdMc / sdTh
                                                   : ((sdMc == 0.0) ? 1.0 : 0.0));
        if (!divergent && sdTh > 0.0 && sdMc > 0.0)
            maxRelDiffFinite = std::max(maxRelDiffFinite, std::fabs(ratio - 1.0));
        std::cout << "| " << fnames[fi] << " | " << std::scientific << std::setprecision(3)
                  << mq << " | " << rho;
        if (divergent) std::cout << "(>=1)";
        std::cout << " | ";
        if (divergent) std::cout << "inf";
        else std::cout << varTh;
        std::cout << " | ";
        if (divergent) std::cout << "inf";
        else std::cout << sdTh;
        std::cout << " | " << sdMc << " | ";
        if (divergent) std::cout << "n/a";
        else std::cout << ratio;
        std::cout << " | " << relvar << std::fixed << std::setprecision(3) << " | " << z
                  << " | ";
        if (divergent) std::cout << "DIVERGENT (rho>=1)";
        std::cout << (ok ? (zerovar ? " OK(zero-var)" : " OK") : " CHECK FAILED");
        std::cout << " |\n";
    }

    if (sink < 0.0) { std::cout << "unexpected\n"; return 1; }
    std::cout << "\nsummary: total fields=" << totalFields
              << ", finite-rho=" << finiteFields << ", divergent(rho>=1)=" << divergentFields
              << ", max |sd_MC/sd_theory - 1| (finite nonzero)=" << std::scientific
              << std::setprecision(3) << maxRelDiffFinite << std::fixed << "\n";
    std::cout << "checks (pooled MC |z|<=3): "
              << (anyFail ? ("FAILED: " + failList) : "ALL OK") << "\n";
    std::cout << "\nnote: Exp043 verifies rho(M2)<1 and theoretical vs MC variance for 3D 16^3 fields.\n";
    return 0;
}
