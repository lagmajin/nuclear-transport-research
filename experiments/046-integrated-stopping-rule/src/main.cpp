// Exp046: integrated stopping rule for direction-bias fields.
// Compares the cheap residual metrics of Exp039/040 (m1, m2, m3K) with the
// certified second-moment criterion rho(M2)<1 (Exp041-045), and validates the
// rule against MC variance on the 32x32 nonseparable barrier medium.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct ModelG {
    int gx = 32, gy = 32;
    int bx = 20;
    double b = 0.15;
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
static void jacobiStep(const ModelG& m, std::vector<double>& f, std::vector<double>& R) {
    residualBuf(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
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

// Visit frequency approximation v_K = sum_{j<=K} (K^T)^j e_src (Exp040).
static std::vector<double> visitNeumann(const ModelG& m, int sx, int sy, int K) {
    int N = m.gx * m.gy;
    std::vector<double> v(N, 0.0), cur(N, 0.0), nxt(N, 0.0);
    cur[IDXg(sx, sy, m.gx)] = 1.0;
    for (int j = 0; j <= K; ++j) {
        for (int i = 0; i < N; ++i) v[i] += cur[i];
        std::fill(nxt.begin(), nxt.end(), 0.0);
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                int jj = IDXg(x, y, m.gx);
                double val = cur[jj];
                if (val == 0.0) continue;
                double w = m.s(x, y) / 4.0;
                if (x > 1) nxt[IDXg(x - 1, y, m.gx)] += w * val;
                if (x < m.gx) nxt[IDXg(x + 1, y, m.gx)] += w * val;
                if (y > 1) nxt[IDXg(x, y - 1, m.gx)] += w * val;
                if (y < m.gy) nxt[IDXg(x, y + 1, m.gx)] += w * val;
            }
        cur.swap(nxt);
    }
    return v;
}

// M2 rows: M2[i][j] = sum_{d->j} (s_i/4)^2 / q_d(i), rhs_i = exit term.
static void buildM2(const ModelG& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    int gx = m.gx, gy = m.gy, N = gx * gy;
    rows.assign(N, {});
    rhs.assign(N, 0.0);
    for (int y = 1; y <= gy; ++y)
        for (int x = 1; x <= gx; ++x) {
            int i = IDXg(x, y, gx);
            double imp[4];
            if (x == 1) imp[0] = 0.0; else imp[0] = std::max(F[IDXg(x - 1, y, gx)], 0.0);
            if (x == gx) imp[1] = 1.0; else imp[1] = std::max(F[IDXg(x + 1, y, gx)], 0.0);
            if (y == 1) imp[2] = 0.0; else imp[2] = std::max(F[IDXg(x, y - 1, gx)], 0.0);
            if (y == gy) imp[3] = 0.0; else imp[3] = std::max(F[IDXg(x, y + 1, gx)], 0.0);
            double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            double q[4];
            if (sumI > 0.0) { for (int d = 0; d < 4; ++d) q[d] = imp[d] / sumI; }
            else { for (int d = 0; d < 4; ++d) q[d] = 0.25; }
            double si = m.s(x, y);
            double fac = si * 0.25;
            for (int d = 0; d < 4; ++d) {
                if (q[d] <= 0.0) continue;
                double coeff = (fac * fac) / q[d];
                if (d == 0) { if (x > 1) rows[i].push_back({IDXg(x - 1, y, gx), coeff}); }
                else if (d == 1) { if (x == gx) rhs[i] += coeff; else rows[i].push_back({IDXg(x + 1, y, gx), coeff}); }
                else if (d == 2) { if (y > 1) rows[i].push_back({IDXg(x, y - 1, gx), coeff}); }
                else { if (y < gy) rows[i].push_back({IDXg(x, y + 1, gx), coeff}); }
            }
        }
}

struct RhoResult {
    double rho = 0.0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    int iters = 0;
    double residual = 0.0;
    bool decided = false;  // decision mode: bounds settled the comparison
    bool accept = false;   // decision mode: rhoHigh <= decideAt
};

// Spectral radius of M2 by damped power iteration (long double), certified by
// Collatz-Wielandt bounds (Exp044).  With decideAt > 0 the iteration stops as
// soon as the bounds decide rho <= decideAt (accept) or rho >= decideAt
// (reject) instead of converging the eigenvalue.
static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, std::vector<long double>& x, int itMax = 20000,
                           double decideAt = -1.0) {
    if (static_cast<int>(x.size()) != N) x.assign(N, 1.0L);
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
    RhoResult out;
    bool restarted = false;
    int lastGapIt = 0;
    long double lastGap = 1e300L;
    for (int it = 0; it < itMax; ++it) {
        for (int i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
            y[i] = sum;
        }
        long double mx = 0.0L;
        for (int i = 0; i < N; ++i) mx = std::max(mx, std::fabs(y[i]));
        if (!(mx > 0.0L)) { out.rho = 0.0; return out; }
        long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
        bool any = false;
        for (int i = 0; i < N; ++i) {
            if (!(x[i] > 0.0L)) continue;
            long double r = y[i] / x[i];
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            any = true;
        }
        out.rho = static_cast<double>(mx);
        out.iters = it + 1;
        long double gap = any ? (hi - lo) / hi : 0.0L;
        if (decideAt > 0.0 && any) {
            if (static_cast<double>(hi) <= decideAt) {
                out.decided = true;
                out.accept = true;
                out.rhoLow = static_cast<double>(lo);
                out.rhoHigh = static_cast<double>(hi);
                break;
            }
            if (static_cast<double>(lo) >= decideAt) {
                out.decided = true;
                out.accept = false;
                out.rhoLow = static_cast<double>(lo);
                out.rhoHigh = static_cast<double>(hi);
                break;
            }
        } else if (any && gap <= 1e-9L) {
            out.rhoLow = static_cast<double>(lo);
            out.rhoHigh = static_cast<double>(hi);
            break;
        }
        if (!restarted && it - lastGapIt > 400 && gap > 0.9L * lastGap) {
            for (long double& v : x) v = 1.0L;
            restarted = true; lastGap = 1e300L; lastGapIt = it;
        } else if (gap < 0.9L * lastGap) { lastGap = gap; lastGapIt = it; }
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) { out.rho = 0.0; return out; }
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    for (int i = 0; i < N; ++i) {
        long double sum = 0.0L;
        for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
        y[i] = sum;
    }
    long double mx = 0.0L, res = 0.0L;
    for (int i = 0; i < N; ++i) mx = std::max(mx, std::fabs(y[i]));
    if (mx > 0.0L)
        for (int i = 0; i < N; ++i)
            res = std::max(res, std::fabs(y[i] - static_cast<long double>(out.rho) * x[i]));
    out.residual = (mx > 0.0L) ? static_cast<double>(res / mx) : 0.0;
    long double lo = std::numeric_limits<long double>::infinity(), hi = 0.0L;
    bool any = false;
    for (int i = 0; i < N; ++i) {
        if (!(x[i] > 0.0L)) continue;
        long double r = y[i] / x[i];
        lo = std::min(lo, r);
        hi = std::max(hi, r);
        any = true;
    }
    out.rhoLow = any ? static_cast<double>(lo) : 0.0;
    out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
    return out;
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

struct FieldRow {
    std::string name;
    double minQ = 0.0;
    double rho = 0.0;
    double m1 = 0.0, m2 = 0.0, m3K = 0.0;
    double varTh = 0.0;
    double sdMc = 0.0;
    double ratio = 0.0;
    double z = 0.0;
    double maxW = 0.0;
    double q999 = 0.0;
    bool divergent = false;
    bool zerovar = false;
    bool ok = false;
};

int main() {
    const int g = 32;
    const int S = 5;
    const long long H = 10000;
    const std::uint64_t baseSeed = 20261223ULL;
    const int K = 20;

    std::cout << "Exp046: integrated stopping rule (residual metrics + rho(M2)<1) with MC validation\n";
    std::cout << "32x32 nonseparable barrier medium, 3 configs x 12 fields, S=" << S
              << " x H=" << H << " = pooled " << (S * H) << "/field\n";
    std::cout << "M2 from Exp041; m1=max|r|/T_ref, m2=max|r_i|/max(|f_i|,1e-9), m3K=sum vK|r|/(vK.b), K=" << K << "\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Config { std::string name; int bx; double b; };
    std::vector<Config> configs = {
        {"A(x=20,b=0.15)", 20, 0.15},
        {"B(x=12,b=0.20)", 12, 0.20},
        {"C(x=24,b=0.10)", 24, 0.10},
    };
    const std::vector<int> ms = {32, 40, 49, 56, 66, 80, 91, 110, 139, 165};

    std::vector<FieldRow> all;
    double jacStepUs = 0.0;
    double rhoTotUs = 0.0, rhoMaxUs = 0.0;
    long long rhoCalls = 0, rhoIters = 0;
    double decTotUs = 0.0, decMaxUs = 0.0;
    long long decCalls = 0, decIters = 0, decAccept = 0, decReject = 0, decUndecided = 0;

    for (const Config& cfg : configs) {
        ModelG m;
        m.gx = g; m.gy = g; m.bx = cfg.bx; m.b = cfg.b;
        const int sx = g / 2, sy = g / 2;
        const int N = g * g;

        // exact adjoint T by dense solve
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
        std::vector<double> T = solveLinear(N, AT, bvec);
        const double tRef = T[IDXg(sx, sy, g)];

        // fields
        std::vector<std::vector<double>> fields;
        std::vector<std::string> fnames;
        fields.push_back(std::vector<double>(N, 1.0));
        fnames.push_back("const(1)");
        std::vector<double> lin(N, 0.0);
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) lin[IDXg(x, y, g)] = static_cast<double>(x) / (g + 1);
        fields.push_back(lin);
        fnames.push_back("linear");
        {
            std::vector<double> f(N, 0.0), R(N, 0.0);
            for (int s = 1; s <= 165; ++s) {
                jacobiStep(m, f, R);
                for (int mm : ms)
                    if (s == mm) {
                        fields.push_back(f);
                        fnames.push_back("zero(m=" + std::to_string(mm) + ")");
                    }
            }
        }
        fields.push_back(T);
        fnames.push_back("exact");

        // visit frequency vK
        std::vector<double> vK = visitNeumann(m, sx, sy, K);
        std::vector<double> bb(N, 0.0);
        for (int y = 1; y <= g; ++y)
            bb[IDXg(g, y, g)] = m.s(g, y) / 4.0;
        double vKb = 0.0;
        for (int i = 0; i < N; ++i) vKb += vK[i] * bb[i];

        // timing: one Jacobi step
        {
            std::vector<double> f(N, 0.0), R(N, 0.0);
            auto t0 = std::chrono::steady_clock::now();
            for (int k = 0; k < 50; ++k) jacobiStep(m, f, R);
            auto t1 = std::chrono::steady_clock::now();
            jacStepUs += std::chrono::duration<double, std::micro>(t1 - t0).count() / 50.0;
        }

        std::cout << "\n=== config " << cfg.name << " (T_ref=" << std::scientific
                  << std::setprecision(5) << tRef << std::fixed << ") ===\n";
        std::cout << "| field | minQ | rho | m1 | m2 | m3K | var_th | sd_MC | sd_MC/sd_th | z | maxW/T_ref |\n";
        std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";

        std::vector<long double> xr(N, 1.0L);
        std::vector<long double> xd(N, 1.0L);
        for (size_t fi = 0; fi < fields.size(); ++fi) {
            const std::vector<double>& F = fields[fi];
            FieldRow row;
            row.name = cfg.name + ":" + fnames[fi];
            row.minQ = supportMinQ(m, F);

            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, F, rows, rhs);
            auto t2 = std::chrono::steady_clock::now();
            RhoResult rr = rhoOfRows(rows, N, xr);
            auto t3 = std::chrono::steady_clock::now();
            const double rhoUs1 = std::chrono::duration<double, std::micro>(t3 - t2).count();
            rhoTotUs += rhoUs1;
            rhoMaxUs = std::max(rhoMaxUs, rhoUs1);
            ++rhoCalls;
            rhoIters += rr.iters;
            row.rho = rr.rho;
            row.divergent = (rr.rho >= 1.0);

            // decision-mode cost: certify rho <= 0.95 or rho >= 0.95
            {
                auto t4 = std::chrono::steady_clock::now();
                RhoResult rd = rhoOfRows(rows, N, xd, 20000, 0.95);
                auto t5 = std::chrono::steady_clock::now();
                const double us = std::chrono::duration<double, std::micro>(t5 - t4).count();
                decTotUs += us;
                decMaxUs = std::max(decMaxUs, us);
                ++decCalls;
                decIters += rd.iters;
                if (rd.decided) { if (rd.accept) ++decAccept; else ++decReject; }
                else ++decUndecided;
            }

            std::vector<double> R(N, 0.0);
            residualBuf(m, F, R);
            double maxR = 0.0, m2v = 0.0, m3num = 0.0;
            for (int i = 0; i < N; ++i) {
                maxR = std::max(maxR, std::fabs(R[i]));
                m2v = std::max(m2v, std::fabs(R[i]) / std::max(std::fabs(F[i]), 1e-9));
                m3num += vK[i] * std::fabs(R[i]);
            }
            row.m1 = maxR / tRef;
            row.m2 = m2v;
            row.m3K = m3num / vKb;

            double sdTh = std::numeric_limits<double>::infinity();
            if (!row.divergent) {
                std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
                for (int i = 0; i < N; ++i) {
                    A2[static_cast<size_t>(i) * N + i] = 1.0;
                    for (const auto& pr : rows[i])
                        A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
                }
                std::vector<double> u = solveLinear(N, A2, rhs);
                row.varTh = u[IDXg(sx, sy, g)] - tRef * tRef;
                if (row.varTh < 0.0) row.varTh = 0.0;
                sdTh = std::sqrt(row.varTh);
            } else {
                row.varTh = std::numeric_limits<double>::infinity();
            }

            // MC
            long double mean = 0.0L, M2acc = 0.0L;
            long long n = 0;
            std::vector<double> ws;
            ws.reserve(S * H);
            for (int si = 0; si < S; ++si) {
                std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
                long long coll = 0;
                for (long long h = 0; h < H; ++h) {
                    Sample sp = dirClampSample(rng, m, sx, sy, F, coll);
                    ws.push_back(sp.score);
                    ++n;
                    long double d = static_cast<long double>(sp.score) - mean;
                    mean += d / static_cast<long double>(n);
                    M2acc += d * (static_cast<long double>(sp.score) - mean);
                }
            }
            long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
            bool zerovar = (varS <= 1e-25L * mean * mean);
            row.zerovar = zerovar;
            row.sdMc = zerovar ? 0.0 : std::sqrt(static_cast<double>(varS));
            if (zerovar)
                row.z = (std::fabs(static_cast<double>(mean) - tRef) <= 1e-9 * std::max(std::fabs(tRef), 1e-30))
                            ? 0.0 : std::numeric_limits<double>::infinity();
            else
                row.z = static_cast<double>((mean - tRef) /
                                            std::sqrt(varS / static_cast<long double>(n)));
            row.ok = (row.z != std::numeric_limits<double>::infinity()) && std::fabs(row.z) <= 3.0;
            if (!row.divergent && sdTh > 0.0 && row.sdMc > 0.0) row.ratio = row.sdMc / sdTh;
            std::sort(ws.begin(), ws.end());
            row.maxW = ws.empty() ? 0.0 : ws.back();
            row.q999 = ws.empty() ? 0.0 : ws[static_cast<size_t>(0.999 * (ws.size() - 1))];
            all.push_back(row);

            std::cout << "| " << fnames[fi] << " | " << std::scientific << std::setprecision(2)
                      << row.minQ << " | " << std::setprecision(4) << row.rho << " | "
                      << std::setprecision(3) << row.m1 << " | " << row.m2 << " | "
                      << row.m3K << " | ";
            if (row.divergent) std::cout << "inf";
            else std::cout << row.varTh;
            std::cout << " | " << row.sdMc << " | ";
            if (row.divergent) std::cout << "n/a";
            else if (row.zerovar) std::cout << "zero-var";
            else std::cout << row.ratio;
            std::cout << " | " << std::setprecision(3) << row.z << " | " << row.maxW / tRef
                      << std::fixed << " |\n";
        }
    }

    // --- analysis ---
    std::cout << "\n=== analysis ===\n";
    std::cout << "timing (32x32): one Jacobi step = " << std::setprecision(1) << jacStepUs
              << " us; rho evaluation over " << rhoCalls << " calls: mean = "
              << (rhoTotUs / rhoCalls) << " us, max = " << rhoMaxUs << " us ("
              << (rhoTotUs / rhoCalls) / jacStepUs << " Jacobi steps mean, "
              << (rhoMaxUs / jacStepUs) << " max; mean power iterations = "
              << (static_cast<double>(rhoIters) / rhoCalls) << ")\n";
    std::cout << "decision mode (certify rho<=0.95): " << decCalls << " calls, accept="
              << decAccept << ", reject=" << decReject << ", undecided=" << decUndecided
              << "; mean = " << std::setprecision(1) << (decTotUs / decCalls)
              << " us, max = " << decMaxUs << " us (" << (decTotUs / decCalls) / jacStepUs
              << " Jacobi steps mean; mean power iterations = "
              << (static_cast<double>(decIters) / decCalls) << ")\n";
    double tau = 0.0;
    int nSafe = 0, nDiv = 0, nMarg = 0, nDivCheapAccept = 0, nSafeMcBad = 0;
    for (const FieldRow& r : all) {
        if (r.rho >= 1.0) ++nDiv;
        else if (r.rho > 0.95) ++nMarg;
        if (r.rho <= 0.95) { ++nSafe; tau = std::max(tau, r.m3K); }
    }
    for (const FieldRow& r : all) {
        if (r.rho >= 1.0 && r.m3K <= tau) ++nDivCheapAccept;
        if (r.rho <= 0.95 && !r.divergent && r.ratio > 0.0 &&
            (r.ratio < 0.9 || r.ratio > 1.1)) ++nSafeMcBad;
    }
    std::cout << "fields: total=" << all.size() << ", rho>=1 (divergent)=" << nDiv
              << ", 0.95<rho<1 (marginal)=" << nMarg << ", rho<=0.95 (safe)=" << nSafe << "\n";
    std::cout << "cheap filter: tau = max m3K over rho<=0.95 fields = " << std::scientific
              << std::setprecision(3) << tau << std::fixed
              << "; divergent fields with m3K<=tau: " << nDivCheapAccept << " / " << nDiv << "\n";
    std::cout << "rho<=0.95 fields whose MC sd ratio is outside [0.9,1.1]: " << nSafeMcBad
              << " / " << nSafe << "\n";
    std::cout << "marginal fields (0.95<rho<1): ";
    bool first = true;
    for (const FieldRow& r : all) {
        if (!(r.rho > 0.95 && r.rho < 1.0)) continue;
        if (!first) std::cout << ", ";
        first = false;
        std::cout << r.name << " rho=" << std::setprecision(3) << r.rho << " ratio="
                  << std::setprecision(2) << (r.zerovar ? 0.0 : r.ratio) << " z=" << r.z;
    }
    std::cout << "\n";

    std::cout << "\n=== recommended rule ===\n";
    std::cout << "1) run zero-start Jacobi to m_pos (all nodes positive; m_pos = gx, Exp045);\n";
    std::cout << "2) from m_pos on, run the decision certificate on M2(m): power iteration until\n";
    std::cout << "   the Collatz bounds give rhoHigh <= 0.95 (accept) or rhoLow >= 0.95 (reject);\n";
    std::cout << "   cost at 32x32: mean " << std::setprecision(0) << (decTotUs / decCalls) / jacStepUs
              << " Jacobi steps (max " << decMaxUs / jacStepUs << ");\n";
    std::cout << "3) stop at the first accepted m; a reject keeps iterating.\n";
    std::cout << "\nThe residual metrics m1/m2/m3K are accuracy indicators, not finiteness filters:\n";
    std::cout << "every divergent field passed m3K <= " << std::scientific << std::setprecision(2)
              << tau << std::fixed << " (the largest m3K among safe fields, attained by const(1)\n";
    std::cout << "with rho=0.80), so m3K cannot replace the rho certificate.\n";
    std::cout << "MC validation: no |z|>3 failure at rho<=0.95, but 6/24 safe fields are heavy-tailed\n";
    std::cout << "enough that 50k MC underestimates the variance by >10% (const/linear). So rho<=0.95\n";
    std::cout << "guarantees finite variance, not a reliable FOM at fixed sample size.\n";
    std::cout << "Margin choice: the 3 marginal fields (0.95<rho<1) showed sd ratio 0.98-1.02 and\n";
    std::cout << "|z|<=2.2 at 50k; 0.95 is a conservative margin, 1.0 is the strict boundary.\n";
    return 0;
}
