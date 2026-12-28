// Exp121: does the fitted lognormal-type tail predict the actual second moment?
// For each source: E[W^2] implied by the lognormal tail fit (empirical below u +
// fitted tail above u) vs the exact E_src[u] from the dense second-moment solve,
// with the certified finite rho(M2)=0.9465 as the reference. 3D periodic, 200k.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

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

struct ModelG {
    int gx = 16, gy = 16, gz = 16;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline long long nodeIndex(const ModelG& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
static inline int stepResolve(const ModelG& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) nx = m.gx; else if (nx > m.gx) nx = 1;
    if (ny < 1) ny = m.gy; else if (ny > m.gy) ny = 1;
    if (nz < 1) nz = m.gz; else if (nz > m.gz) nz = 1;
    outIdx = nodeIndex(m, nx, ny, nz);
    return 1;
}

static void residual(const ModelG& m, const std::vector<double>& f,
                     std::vector<double>& R) {
    const int dirs = m.dirs;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double sum = 0.0;
                for (int d = 0; d < dirs; ++d) {
                    long long o = 0;
                    if (stepResolve(m, x, y, z, d, o) == 1) sum += f[o];
                }
                const double si = m.s(x, y);
                const double bi = (x == m.gx) ? si / dirs : 0.0;
                R[i] = (f[i] - (si / dirs) * sum) - bi;
            }
}
static void jacobiStep(const ModelG& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

// Exp193 observation-only RR/split particle-activity census (single-threaded; counters add no RNG draws and do not change control flow)
static long long g_rrPred = 0, g_rrKill = 0, g_rrSurvive = 0;
static long long g_splitPred = 0, g_splitEvent = 0, g_splitChild = 0;

static double runHistory(std::mt19937_64& rng, const ModelG& m,
                         const std::vector<double>& F, int x, int y, int z,
                         double alpha = 0.0, double beta = 0.0) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    const double wRef = F[nodeIndex(m, x, y, z)];
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({x, y, z, 1.0});
    double score = 0.0;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            double w = p.w * m.s(p.x, p.y);
            double imp[6];
            int stt[6];
            long long dst[6];
            for (int d = 0; d < m.dirs; ++d) {
                dst[d] = 0;
                stt[d] = stepResolve(m, p.x, p.y, p.z, d, dst[d]);
                if (stt[d] == 1) imp[d] = F[dst[d]];
                else if (stt[d] == 0) imp[d] = 1.0;
                else imp[d] = 0.0;
            }
            double sumI = 0.0;
            for (int d = 0; d < m.dirs; ++d) {
                if (imp[d] < 0.0) imp[d] = 0.0;
                sumI += imp[d];
            }
            int dir = m.dirs - 1;
            double q = 1.0 / m.dirs;
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * m.dirs);
                if (dir > m.dirs - 1) dir = m.dirs - 1;
                q = 1.0 / m.dirs;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                for (int d = 0; d < m.dirs; ++d) {
                    cum += imp[d];
                    if (r < cum) { dir = d; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
            }
            w *= (1.0 / m.dirs) / q;
            if (stt[dir] == 0) { score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * F[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) { ++g_splitPred;
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) { ++g_splitEvent; g_splitChild += nsplit - 1;
                        for (int k = 1; k < nsplit; ++k) st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) { ++g_rrPred;
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) { ++g_rrKill; break; }
                    ++g_rrSurvive;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return score;
}

// ---------- tail models on exceedances y_i = W_i - u ----------

struct Fit { double p1 = 0.0, p2 = 0.0, ll = 0.0; };

// generic 2-parameter MLE by coordinate golden sections
template <typename LL>
static Fit optimize2(LL ll, double a1, double b1, double a2, double b2,
                     double x1s, double x2s) {
    double x1 = x1s, x2 = x2s;
    for (int round = 0; round < 10; ++round) {
        {
            double a = a1, b = b1;
            for (int it = 0; it < 50; ++it) {
                const double c = b - 0.6180339887498949 * (b - a);
                const double d = a + 0.6180339887498949 * (b - a);
                if (ll(c, x2) > ll(d, x2)) b = d; else a = c;
            }
            x1 = 0.5 * (a + b);
        }
        {
            double a = a2, b = b2;
            for (int it = 0; it < 50; ++it) {
                const double c = b - 0.6180339887498949 * (b - a);
                const double d = a + 0.6180339887498949 * (b - a);
                if (ll(x1, c) > ll(x1, d)) b = d; else a = c;
            }
            x2 = 0.5 * (a + b);
        }
    }
    return {x1, x2, ll(x1, x2)};
}

// GPD(shape xi, scale sigma)
static Fit fitGpd(const std::vector<double>& y) {
    auto ll = [&](double xi, double sigma) {
        double v = 0.0;
        for (double yi : y) {
            const double t = 1.0 + xi * yi / sigma;
            if (!(t > 0.0)) return -1e300;
            v += -std::log(sigma) - (1.0 + 1.0 / xi) * std::log(t);
        }
        return v;
    };
    return optimize2(ll, -0.4, 0.9, 1e-6, 10.0, 0.2, 0.1);
}

// Weibull-type tail S(t)=exp(-c t^beta), params (beta, log c)
static Fit fitWeibull(const std::vector<double>& y, double u) {
    auto ll = [&](double beta, double logc) {
        const double c = std::exp(logc);
        if (beta <= 0.0) return -1e300;
        double v = 0.0;
        for (double yi : y) {
            const double t = u + yi;
            v += std::log(c) + std::log(beta) + (beta - 1.0) * std::log(t) -
                 c * (std::pow(t, beta) - std::pow(u, beta));
        }
        return v;
    };
    const double logc0 = std::log(-std::log(0.99) / u);
    return optimize2(ll, 0.05, 3.0, logc0 - 15.0, logc0 + 15.0, 1.0, logc0);
}

// lognormal-type tail: W ~ LogNormal(mu, sigma) conditioned on W>u
static Fit fitLognormal(const std::vector<double>& y, double u) {
    auto ll = [&](double mu, double logsig) {
        const double sig = std::exp(logsig);
        double v = 0.0;
        const double a = (std::log(u) - mu) / sig;
        const double surv = 0.5 * std::erfc(a / std::sqrt(2.0));
        if (!(surv > 1e-300)) return -1e300;
        for (double yi : y) {
            const double lt = std::log(u + yi);
            const double d = (lt - mu) / sig;
            v += -logsig - lt - 0.5 * d * d - std::log(surv);
        }
        return v;
    };
    return optimize2(ll, std::log(u) - 5.0, std::log(u) + 10.0, -3.0, 1.5,
                     std::log(u), 0.0);
}

// Vuong z between two per-observation log-likelihood samples
static double vuong(const std::vector<double>& d) {
    const int k = static_cast<int>(d.size());
    double mean = 0.0, m2 = 0.0;
    for (double v : d) mean += v;
    mean /= k;
    for (double v : d) m2 += (v - mean) * (v - mean);
    const double sd = std::sqrt(m2 / k);
    return (sd > 0.0) ? std::sqrt(static_cast<double>(k)) * mean / sd : 0.0;
}

static void buildM2(const ModelG& m, const std::vector<double>& F,
                    std::vector<std::vector<std::pair<int, double>>>& rows,
                    std::vector<double>& rhs) {
    const int dirs = m.dirs;
    const long long N = m.size();
    rows.assign(N, {});
    rhs.assign(N, 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double imp[6];
                int st[6];
                long long dst[6];
                for (int d = 0; d < dirs; ++d) {
                    dst[d] = 0;
                    st[d] = stepResolve(m, x, y, z, d, dst[d]);
                    if (st[d] == 1) imp[d] = std::max(F[dst[d]], 0.0);
                    else if (st[d] == 0) imp[d] = 1.0;
                    else imp[d] = 0.0;
                }
                double sumI = 0.0;
                for (int d = 0; d < dirs; ++d) sumI += imp[d];
                const double si = m.s(x, y);
                const double fac = si / dirs;
                for (int d = 0; d < dirs; ++d) {
                    if (imp[d] <= 0.0) continue;
                    const double q = (sumI > 0.0) ? imp[d] / sumI : 1.0 / dirs;
                    const double coeff = fac * fac / q;
                    if (st[d] == 0) rhs[i] += coeff;
                    else if (st[d] == 1) rows[i].push_back({static_cast<int>(dst[d]), coeff});
                }
            }
}

int main(int argc, char** argv) {
    const bool win = (argc > 1) && (std::string(argv[1]) == "1");
    const int g = 16;
    const int S = 5;
    const long long H = 2000000;  // Exp193: 10x histories (S=5 x 2M = 10M total); Exp123 was 200k x5 = 1M
    const std::uint64_t baseSeed = 20261224ULL;  // Exp193 independent base-B replication (Exp185 two-baseSeed precedent); base A=20261223

    std::cout << "Exp193 (H=10M): lognormal tail fit on the " << (win ? "windowed" : "analog") << " weight distribution\n";
    std::cout << "3D 16x16x16 xyz periodic, m_cert=24, 2M histories per source, threshold k=n/100\n";
    std::cout << "pairwise Vuong z: >0 favors the first model, <-1.96 significant\n";
    std::cout << std::setprecision(6) << std::fixed;

    ModelG m;
    std::vector<double> F(static_cast<size_t>(m.size()), 0.0), R(static_cast<size_t>(m.size()), 0.0);
    for (int k = 0; k < 24; ++k) jacobiStep(m, F, R);
    const int N = static_cast<int>(m.size());

    // exact adjoint T and second moment u = (I-M2)^-1 rhs (dense)
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                int i = nodeIndex(m, x, y, z);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                for (int d = 0; d < m.dirs; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) atT(i, static_cast<int>(o)) -= si / m.dirs;
                    else if (st == 0) bvec[i] += si / m.dirs;
                }
            }
    std::vector<double> T = solveLinear(N, AT, bvec);
    std::vector<std::vector<std::pair<int, double>>> rows;
    std::vector<double> rhs;
    buildM2(m, F, rows, rhs);
    std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
    for (int i = 0; i < N; ++i) {
        A2[static_cast<size_t>(i) * N + i] = 1.0;
        for (const auto& pr : rows[i]) A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
    }
    std::vector<double> uDense = solveLinear(N, A2, rhs);

    struct Src { std::string name; int kind; };
    const std::vector<Src> srcs = {{"point", 0}};

    std::cout << "\n| source | model | params | logLik | z vs GPD | z vs Weibull | z vs lognormal |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 0) srcNodes.push_back(nodeIndex(m, 8, 8, 8));
        else if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, 1, y, z)); }
        else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        std::uniform_int_distribution<int> pick(0, static_cast<int>(srcNodes.size()) - 1);
        std::vector<double> ws;
        ws.reserve(static_cast<size_t>(S * H));
        std::vector<double> seedSumsq(static_cast<size_t>(S), 0.0);
        std::vector<long long> seedCnt(static_cast<size_t>(S), 0), seedZero(static_cast<size_t>(S), 0);
        for (int si = 0; si < S; ++si) {
            std::mt19937_64 rng(baseSeed + 101ULL * (si + 1));
            for (long long h = 0; h < H; ++h) {
                const int start = srcNodes[pick(rng)];
                const double sc = runHistory(rng, m, F, start % g + 1, (start / g) % g + 1,
                                             start / (g * g) + 1,
                                             win ? 0.1 : 0.0, win ? 4.0 : 0.0);
                if (sc > 0.0) { ws.push_back(sc); seedSumsq[si] += sc * sc; ++seedCnt[si]; }
                else { ++seedZero[si]; }
            }
        }
        std::cout << "  [Exp193 activity] " << (win ? "window" : "analog")
                  << " histories=" << (static_cast<long long>(S) * H)
                  << " rrEntry=" << g_rrPred << " rrKill=" << g_rrKill
                  << " rrSurviveBoost=" << g_rrSurvive << " splitPred=" << g_splitPred
                  << " splitEvent=" << g_splitEvent << " splitExtraChild=" << g_splitChild
                  << std::fixed << "\n";
        std::sort(ws.begin(), ws.end(), std::greater<double>());
        const int n = static_cast<int>(ws.size());
        const int k = n / 100;
        const double u = ws[k];
        std::vector<double> y;
        y.reserve(k);
        for (int i = 0; i < k; ++i) y.push_back(ws[i] - u);

        Fit fg = fitGpd(y);
        Fit fw = fitWeibull(y, u);
        Fit fl = fitLognormal(y, u);

        std::vector<double> dG_W, dG_L, dW_L;
        for (double yi : y) {
            const double lg = -std::log(fg.p2) - (1.0 + 1.0 / fg.p1) *
                              std::log(1.0 + fg.p1 * yi / fg.p2);
            const double c = std::exp(fw.p2);
            const double t = u + yi;
            const double lw = std::log(c) + std::log(fw.p1) + (fw.p1 - 1.0) * std::log(t) -
                              c * (std::pow(t, fw.p1) - std::pow(u, fw.p1));
            const double sig = std::exp(fl.p2);
            const double a = (std::log(u) - fl.p1) / sig;
            const double surv = 0.5 * std::erfc(a / std::sqrt(2.0));
            const double lt = std::log(t);
            const double dd = (lt - fl.p1) / sig;
            const double ln = -fl.p2 - lt - 0.5 * dd * dd - std::log(surv);
            dG_W.push_back(lg - lw);
            dG_L.push_back(lg - ln);
            dW_L.push_back(lw - ln);
        }

        // z[row][col] = Vuong z of (row model - col model); z>0 favors the row model
        const double zGW = vuong(dG_W), zGL = vuong(dG_L), zWL = vuong(dW_L);
        char buf[128];
        std::snprintf(buf, sizeof buf, "xi=%.3f sig=%.2e", fg.p1, fg.p2);
        std::cout << "| " << s.name << " | GPD/Pareto | " << buf << " | " << std::scientific
                  << std::setprecision(4) << fg.ll << std::fixed << " | - | "
                  << std::setprecision(2) << zGW << " | " << zGL << " |\n";
        std::snprintf(buf, sizeof buf, "beta=%.3f c=%.2e", fw.p1, std::exp(fw.p2));
        std::cout << "| " << s.name << " | Weibull | " << buf << " | " << std::scientific
                  << std::setprecision(4) << fw.ll << std::fixed << " | "
                  << std::setprecision(2) << -zGW << " | - | " << zWL << " |\n";
        std::snprintf(buf, sizeof buf, "mu=%.3f sig=%.3f", fl.p1, std::exp(fl.p2));
        std::cout << "| " << s.name << " | lognormal | " << buf << " | " << std::scientific
                  << std::setprecision(4) << fl.ll << std::fixed << " | "
                  << std::setprecision(2) << -zGL << " | " << -zWL << " | - |\n";        // E[W^2] implied by the fitted lognormal tail vs the exact value
        {
            const double logu = std::log(u);
            const double sigL = std::exp(fl.p2);
            const double aL = (logu - fl.p1) / sigL;
            const double survL = 0.5 * std::erfc(aL / std::sqrt(2.0));
            const double a2 = (logu - fl.p1 - 2.0 * sigL * sigL) / sigL;
            const double surv2 = 0.5 * std::erfc(a2 / std::sqrt(2.0));
            const double eCond = std::exp(2.0 * fl.p1 + 2.0 * sigL * sigL) * surv2 / survL;
            double eBelow = 0.0;
            for (int i = k; i < n; ++i) eBelow += ws[i] * ws[i];
            eBelow /= n;
            const double eImplied = eBelow + (static_cast<double>(k) / n) * eCond;
            const double pSrc = 1.0 / static_cast<double>(srcNodes.size());
            double tSrc = 0.0, uSrc = 0.0;
            for (int i : srcNodes) { tSrc += pSrc * T[i]; uSrc += pSrc * uDense[i]; }
            std::cout << "  [" << s.name << (win ? " window" : " analog") << "] T_src=" << std::scientific << std::setprecision(4)
                      << tSrc << " E_implied/T^2=" << eImplied / (tSrc * tSrc)
                      << " E_actual/T^2=" << uSrc / (tSrc * tSrc)
                      << " ratio=" << eImplied / uSrc
                      << " rho=0.9465 certified<1" << std::fixed << "\n";
            // ---- Exp193: robust hybrid tail correction (Issue #2 / Exp159 finite-tail bias) ----
            // Keep the EMPIRICAL observed exceedance second-moment sum over [u, Wmax] instead of
            // replacing all top-k weights by the fitted conditional mean eCond; use the lognormal
            // model only for the genuinely UNOBSERVED far tail (W > Wmax). Disjoint regions, no
            // double count; survL/k/n printed for the empirical-vs-model tail-probability check.
            {
                const double Wmax = ws[0];  // ws sorted descending
                double eEmpTop = 0.0;
                for (int i = 0; i < k; ++i) eEmpTop += ws[i] * ws[i];
                eEmpTop /= n;  // sample-average contribution of observed exceedances in [u, Wmax]
                // E[W^2 1_{W>Wmax}] under the fitted lognormal (un-normalized far-tail integral):
                const double aM2 = (std::log(Wmax) - fl.p1 - 2.0 * sigL * sigL) / sigL;
                const double tailBeyondMax = std::exp(2.0 * fl.p1 + 2.0 * sigL * sigL)
                                             * 0.5 * std::erfc(aM2 / std::sqrt(2.0));
                const double eHybrid = eBelow + eEmpTop + tailBeyondMax;
                const double empFrac = static_cast<double>(k) / n;
                std::cout << "  [Exp193 hybrid] survL=" << survL << " k/n=" << empFrac
                          << " Wmax=" << Wmax
                          << " E_hybrid/T^2=" << eHybrid / (tSrc * tSrc)
                          << " ratio_hybrid=" << eHybrid / uSrc
                          << " (old ratio=" << eImplied / uSrc << ")"
                          << " E_actual/T^2=" << uSrc / (tSrc * tSrc)
                          << std::fixed << "\n";
                // ---- Exp193: RR/split zero-mass normalization + apples-to-apples M2 reference ----
                // runHistory returns 0 when RR/split kills the whole particle tree before any
                // scoring event; the MC loop keeps only sc>0, so n=ws.size() is the POSITIVE count
                // and the sums above are the positive-conditional second moment E[sc^2 | sc>0].
                // The unconditional per-source-history second moment includes the killed/zero mass:
                //   E[sc^2] = P(sc>0) * E[sc^2 | sc>0] = fPos * M2_cond,  fPos = n / (S*H).
                // fPos is exact probability-mass (hurdle) normalization, NOT a factor tuned to dense.
                const long long nTot = static_cast<long long>(S) * H;
                const double fPos = static_cast<double>(n) / static_cast<double>(nTot);
                const double m2Cond = eBelow + eEmpTop;              // (1/n) sum_all ws^2, positive scale
                const double m2Uncond = fPos * m2Cond;               // zero-mass corrected per source history
                const double eHybridUncond = fPos * eHybrid;         // model tail on unconditional scale
                const double eImpliedUncond = fPos * eImplied;
                std::cout << "  [Exp193 m2ref] N_tot=" << nTot << " n_pos=" << n
                          << " f_pos=" << fPos
                          << " M2_cond/T^2=" << m2Cond / (tSrc * tSrc)
                          << " tailBeyondMax/T^2=" << tailBeyondMax / (tSrc * tSrc)
                          << " M2_uncond/T^2=" << m2Uncond / (tSrc * tSrc)
                          << " Ehyb_uncond/T^2=" << eHybridUncond / (tSrc * tSrc)
                          << " Eimp_uncond/T^2=" << eImpliedUncond / (tSrc * tSrc)
                          << " dense_analog/T^2=" << uSrc / (tSrc * tSrc)
                          << " ratio_cond_vs_dense=" << m2Cond / uSrc
                          << " ratio_uncond_vs_dense=" << m2Uncond / uSrc
                          << std::fixed << "\n";
                // ---- Exp193: per-seed empirical M2 replicate CI + unbiasedness z (AGENTS.md |z|<=3) ----
                // seedSumsq/seedCnt give each parent seed's positive-count empirical second moment;
                // the rng stream and ws/eImplied/eHybrid are unchanged (additive accumulation only).
                double meanM2 = 0.0;
                for (int si = 0; si < S; ++si)
                    meanM2 += seedCnt[si] > 0 ? seedSumsq[si] / static_cast<double>(seedCnt[si]) : 0.0;
                meanM2 /= static_cast<double>(S);
                double varM2 = 0.0;
                for (int si = 0; si < S; ++si) {
                    const double m2si = seedCnt[si] > 0 ? seedSumsq[si] / static_cast<double>(seedCnt[si]) : 0.0;
                    varM2 += (m2si - meanM2) * (m2si - meanM2);
                }
                const double sdM2 = (S > 1) ? std::sqrt(varM2 / static_cast<double>(S - 1)) : 0.0;
                const double seM2 = sdM2 / std::sqrt(static_cast<double>(S));
                const double meanNorm = meanM2 / (tSrc * tSrc);
                const double sdNorm = sdM2 / (tSrc * tSrc);
                const double zDense = (seM2 > 0.0) ? (meanM2 - uSrc) / seM2 : 0.0;
                const double cvPct = (meanM2 > 0.0) ? 100.0 * sdM2 / meanM2 : 0.0;
                long long totPos = 0, totZero = 0;
                for (int si = 0; si < S; ++si) { totPos += seedCnt[si]; totZero += seedZero[si]; }
                std::cout << "  [Exp193 seedCI] S=" << S << " H=" << H
                          << " pos=" << totPos << " zeros=" << totZero
                          << " M2/T^2 mean=" << meanNorm << " sd=" << sdNorm
                          << " CV=" << cvPct << "%"
                          << " z_vs_dense=" << zDense
                          << " dense/T^2=" << uSrc / (tSrc * tSrc)
                          << (win ? "  [window: z vs analog dense is the established cross-estimand RR/split gap, NOT a bias test]"
                                  : "  [analog: |z|<=3 unbiasedness of empirical M2 vs exact dense]")
                          << std::fixed << "\n";
            }
        }
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- all three models are fitted by MLE on the same exceedances (k=n/100).\n";
    std::cout << "- Vuong z>0 favors the first of the pair; |z|>1.96 is significant.\n";
    std::cout << "- GPD: Pareto tail; Weibull-type S=exp(-c t^beta); lognormal-type\n";
    std::cout << "  conditional tail of a LogNormal(mu,sigma) above u.\n";
    return 0;
}
