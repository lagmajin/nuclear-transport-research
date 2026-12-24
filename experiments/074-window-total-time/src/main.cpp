// Exp074: setup inclusive window comparison.
// The window (W=f, [0.1,4]) helped at maxW/T_ref=153 (3D periodic stop),
// hurt at 10.45 (line source, aScale=2) and never fired at 1.38 (2D 64x64).
// Criterion: activate iff a pilot run's maxW/T_ref exceeds theta=30.
// Two independent pilots per field; var*cost compared with never/always.

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <stdexcept>
#include <utility>
#include <vector>

struct Model {
    int gx = 16, gy = 16, gz = 16;
    int dim = 3;
    int dirs = 6;
    int bx = 10;
    double b = 0.15;
    double aScale = 1.0;
    bool px = false, py = false, pz = false;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        aa *= aScale;
        if (x == bx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) { if (m.px) nx = m.gx; else return -1; }
    else if (nx > m.gx) { if (m.px) nx = 1; else return -1; }
    if (ny < 1) { if (m.py) ny = m.gy; else return -1; }
    else if (ny > m.gy) { if (m.py) ny = 1; else return -1; }
    if (nz < 1) { if (m.pz) nz = m.gz; else return -1; }
    else if (nz > m.gz) { if (m.pz) nz = 1; else return -1; }
    outIdx = nodeIndex(m, nx, ny, nz);
    return 1;
}

static std::vector<double> solveLinear(int N, std::vector<double> A, std::vector<double> b) {
    std::vector<std::vector<std::pair<int, double>>> rows(N);
    std::vector<double> diag(N), x(N, 0.0);
    double scale = 0.0;
    for (int i = 0; i < N; ++i) {
        diag[i] = A[static_cast<size_t>(i) * N + i];
        if (std::fabs(diag[i]) < 1e-15) throw std::runtime_error("zero diagonal");
        scale = std::max(scale, std::fabs(b[i]));
        for (int j = 0; j < N; ++j) {
            double v = A[static_cast<size_t>(i) * N + j];
            if (i != j && v != 0.0) rows[i].emplace_back(j, v);
        }
    }
    for (int it = 0; it < 10000; ++it) {
        for (int i = 0; i < N; ++i) {
            double v = b[i];
            for (const auto& e : rows[i]) v -= e.second * x[e.first];
            x[i] = v / diag[i];
        }
        double err = 0.0;
        for (int i = 0; i < N; ++i) {
            double r = diag[i] * x[i] - b[i];
            for (const auto& e : rows[i]) r += e.second * x[e.first];
            err = std::max(err, std::fabs(r));
        }
        if (err <= 1e-13 * std::max(scale, 1e-30)) return x;
    }
    throw std::runtime_error("reference solve did not converge");
}

static void residual(const Model& m, const std::vector<double>& f,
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
static void jacobiStep(const Model& m, std::vector<double>& f,
                       std::vector<double>& R) {
    residual(m, f, R);
    for (size_t i = 0; i < f.size(); ++i) f[i] -= R[i];
}

static void buildM2(const Model& m, const std::vector<double>& F,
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

struct RhoResult { double rho = 0.0, rhoLow = 0.0, rhoHigh = 0.0; };

static RhoResult rhoOfRows(const std::vector<std::vector<std::pair<int, double>>>& rows,
                           int N, int itMax = 40000) {
    std::vector<long double> x(N, 1.0L), y(N, 0.0L);
    RhoResult out;
    for (int it = 0; it < itMax; ++it) {
        for (int i = 0; i < N; ++i) {
            long double sum = 0.0L;
            for (const auto& pr : rows[i]) sum += static_cast<long double>(pr.second) * x[pr.first];
            y[i] = sum;
        }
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
        out.rho = out.rhoHigh;
        if (any && (hi - lo) <= 1e-9L * hi) break;
        long double mx = 0.0L;
        for (long double v : y) mx = std::max(mx, std::fabs(v));
        if (!(mx > 0.0L)) break;
        for (int i = 0; i < N; ++i) x[i] = 0.5L * (y[i] / mx + x[i]);
        long double nm = 0.0L;
        for (long double v : x) nm = std::max(nm, std::fabs(v));
        if (!(nm > 0.0L)) break;
        for (long double& v : x) v = std::fabs(v) / nm;
    }
    return out;
}

struct WalkOut {
    double score = 0.0;
    long long cost = 0;
};

// Window on pred = w*W(pos)/W(start): split above beta, RR below alpha.
static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I,
                          const std::vector<double>& W, double wRef,
                          double alpha, double beta,
                          int sx, int sy, int sz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    struct P { int x, y, z; double w; };
    std::vector<P> st;
    st.push_back({sx, sy, sz, 1.0});
    WalkOut out;
    while (!st.empty()) {
        P p = st.back();
        st.pop_back();
        while (true) {
            ++out.cost;
            double w = p.w * m.s(p.x, p.y);
            double imp[6];
            int stt[6];
            long long dst[6];
            for (int d = 0; d < m.dirs; ++d) {
                dst[d] = 0;
                stt[d] = stepResolve(m, p.x, p.y, p.z, d, dst[d]);
                if (stt[d] == 1) imp[d] = I[dst[d]];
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
            }
            w *= (1.0 / m.dirs) / q;
            if (stt[dir] == 0) { out.score += w; break; }
            if (stt[dir] == -1) break;
            int nx = static_cast<int>(dst[dir] % m.gx) + 1;
            int ny = static_cast<int>((dst[dir] / m.gx) % m.gy) + 1;
            int nz = static_cast<int>(dst[dir] / (static_cast<long long>(m.gx) * m.gy)) + 1;
            if (alpha > 0.0) {
                const double pred = w * W[nodeIndex(m, nx, ny, nz)] / wRef;
                if (pred > beta) {
                    int nsplit = static_cast<int>(std::ceil(pred / beta));
                    if (nsplit > 64) nsplit = 64;
                    if (nsplit > 1) {
                        for (int k = 1; k < nsplit; ++k)
                            st.push_back({nx, ny, nz, w / nsplit});
                        w /= nsplit;
                    }
                } else if (pred < alpha) {
                    const double ps = pred / alpha;
                    if (U(rng) >= ps) break;  // killed
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

struct RunOut {
    double mean = 0.0, sd = 0.0, z = 0.0, maxW = 0.0, ratio = 0.0;
    double cost = 0.0;
};

static RunOut runMc(const Model& m, const std::vector<double>& F,
                    const std::vector<double>& W, const std::vector<int>& src,
                    int S, long long H, std::uint64_t seedBase, double tSrc,
                    double varTh, double alpha, double beta) {
    RunOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    double maxW = 0.0;
    std::uniform_int_distribution<int> pickSrc(0, static_cast<int>(src.size()) - 1);
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            const int start = src[pickSrc(rng)];
            const int x = start % m.gx + 1;
            const int y = (start / m.gx) % m.gy + 1;
            const int z = start / (m.gx * m.gy) + 1;
            const double wRef = W[start];
            WalkOut wo = runHistory(rng, m, F, W, wRef, alpha, beta, x, y, z);
            cost += wo.cost;
            maxW = std::max(maxW, wo.score);
            ++n;
            long double d = static_cast<long double>(wo.score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(wo.score) - mean);
        }
    }
    const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.mean = static_cast<double>(mean);
    out.sd = std::sqrt(static_cast<double>(varS));
    out.z = static_cast<double>((mean - tSrc) / std::sqrt(varS / static_cast<long double>(n)));
    out.maxW = maxW;
    out.cost = static_cast<double>(cost) / n;
    out.ratio = (varTh > 0.0) ? std::sqrt(static_cast<double>(varS) / varTh) : 0.0;
    return out;
}

int main() {
    const int S = 5;
    const long long H = 10000;
    const long long Hp = 2000;  // pilot histories per seed
    const std::uint64_t baseSeed = 20261230ULL;
    const std::uint64_t pilotSeed = 777ULL;
    const double theta = 30.0;  // activation threshold on pilot maxW/T_ref


    std::cout << "Exp074: setup inclusive window comparison\n";
    std::cout << "window W=f [0.1,4]; activate iff pilot maxW/T_ref > theta=" << theta << "\n";
    std::cout << "S=" << S << " x H=" << H << " main histories, 2 pilots of " << (S * Hp)
              << " histories each\n";
    std::cout << std::setprecision(6) << std::fixed;

    struct Case {
        std::string name;
        int dim, gx, gy, gz, bx, mCert, sourceX;
        bool periodic;
        bool lineSrc;
        double aScale, alpha, beta;
    };
    const std::vector<Case> cases = {
        {"source x=4 m=26 off", 3, 16, 16, 16, 10, 26, 4, true, false, 1.0, 0.0, 0.0},
        {"source x=4 m=26 beta=4", 3, 16, 16, 16, 10, 26, 4, true, false, 1.0, 0.10, 4.0},
        {"source x=8 m=26 off", 3, 16, 16, 16, 10, 26, 8, true, false, 1.0, 0.0, 0.0},
        {"source x=8 m=26 beta=4", 3, 16, 16, 16, 10, 26, 8, true, false, 1.0, 0.10, 4.0},
        {"source x=12 m=26 off", 3, 16, 16, 16, 10, 26, 12, true, false, 1.0, 0.0, 0.0},
        {"source x=12 m=26 beta=4", 3, 16, 16, 16, 10, 26, 12, true, false, 1.0, 0.10, 4.0},
    };
    for (const Case& c : cases) {
        const double alpha = c.alpha, beta = c.beta;
        Model m;
        m.dim = c.dim;
        m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim;
        m.bx = c.bx;
        m.aScale = c.aScale;
        m.px = c.periodic; m.py = c.periodic; m.pz = c.periodic;
        const int N = static_cast<int>(m.size());

        std::vector<int> src;
        if (c.lineSrc) { for (int y = 8; y <= 24; ++y) src.push_back(static_cast<int>(nodeIndex(m, 1, y, 1))); }
        else src.push_back(static_cast<int>(nodeIndex(m, c.sourceX, c.gy / 2, (c.dim == 3) ? c.gz / 2 : 1)));
        const double pSrc = 1.0 / static_cast<double>(src.size());

        // exact adjoint T
        std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
        auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
        for (int z = 1; z <= m.gz; ++z)
            for (int y = 1; y <= m.gy; ++y)
                for (int x = 1; x <= m.gx; ++x) {
                    int i = static_cast<int>(nodeIndex(m, x, y, z));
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
        double tSrc = 0.0;
        for (int i : src) tSrc += pSrc * T[i];

        const auto setupStart = std::chrono::steady_clock::now();
        // field at m_cert
        std::vector<double> F(N, 0.0), R(N, 0.0);
        for (int k = 0; k < c.mCert; ++k) jacobiStep(m, F, R);
        const double fieldUs = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - setupStart).count();

        // theoretical variance
        std::vector<std::vector<std::pair<int, double>>> rows;
        std::vector<double> rhs;
        buildM2(m, F, rows, rhs);
        const double fieldAndM2Us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - setupStart).count();
        double minPositiveQ = 1.0;
        int nonpositivePayoffProposals = 0;
        for (int z = 1; z <= m.gz; ++z)
            for (int y = 1; y <= m.gy; ++y)
                for (int x = 1; x <= m.gx; ++x) {
                    double imp[6] = {};
                    int st[6] = {};
                    long long dst[6] = {};
                    double sumI = 0.0;
                    for (int d = 0; d < m.dirs; ++d) {
                        st[d] = stepResolve(m, x, y, z, d, dst[d]);
                        imp[d] = (st[d] == 1) ? F[static_cast<size_t>(dst[d])] : (st[d] == 0 ? 1.0 : 0.0);
                        sumI += imp[d];
                    }
                    for (int d = 0; d < m.dirs; ++d) {
                        if (st[d] < 0) continue;
                        const double qd = (sumI > 0.0) ? imp[d] / sumI : 1.0 / m.dirs;
                        if (!(qd > 0.0)) ++nonpositivePayoffProposals;
                        else minPositiveQ = std::min(minPositiveQ, qd);
                    }
                }
        double varTh = 0.0;
        {
            std::vector<double> A2(static_cast<size_t>(N) * N, 0.0);
            for (int i = 0; i < N; ++i) {
                A2[static_cast<size_t>(i) * N + i] = 1.0;
                for (const auto& pr : rows[i])
                    A2[static_cast<size_t>(i) * N + pr.first] -= pr.second;
            }
            std::vector<double> u = solveLinear(N, A2, rhs);
            double us = 0.0;
            for (int i : src) us += pSrc * u[i];
            varTh = std::max(0.0, us - tSrc * tSrc);
        }

        // two independent pilot runs (analog walk)
        double pilotMax[2] = {0.0, 0.0};
        long long pilotCost = 0;
        for (int pi = 0; pi < 2; ++pi) {
            RunOut po = runMc(m, F, T, src, S, Hp, pilotSeed + 1000ULL * (pi + 1), tSrc,
                              varTh, 0.0, 0.0);
            pilotMax[pi] = po.maxW / tSrc;
            pilotCost += static_cast<long long>(po.cost * S * Hp);
        }
        const bool actPilot = (pilotMax[0] > theta && pilotMax[1] > theta);
        const auto rhoStart = std::chrono::steady_clock::now();
        const RhoResult rhoCert = rhoOfRows(rows, N);
        const double setupUs = fieldAndM2Us + std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - rhoStart).count();
        const bool actRho = (rhoCert.rho > 0.93);

        const auto neverStart = std::chrono::steady_clock::now();
        RunOut never = runMc(m, F, T, src, S, H, baseSeed, tSrc, varTh, 0.0, 0.0);
        const double neverWallUs = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - neverStart).count();
        const auto alwaysStart = std::chrono::steady_clock::now();
        RunOut always = runMc(m, F, F, src, S, H, baseSeed, tSrc, varTh, alpha, beta);
        const double alwaysWallUs = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - alwaysStart).count();
        const double pilotCostRatio = static_cast<double>(pilotCost) / (S * H * never.cost);
        auto vc = [](const RunOut& r) { return r.sd * r.sd * r.cost; };
        const double neverVc = vc(never), alwaysVc = vc(always);
        const double pilotVc = (actPilot ? alwaysVc : neverVc) * (1.0 + pilotCostRatio);
        const double rhoVc = actRho ? alwaysVc : neverVc;  // excludes setup

        std::cout << "\n--- " << c.name << " ---\n";
        std::cout << "  T_src=" << std::scientific << std::setprecision(4) << tSrc
                  << ", var_th=" << varTh << ", rho(m_cert)=" << rhoCert.rho << ", min q=" << std::scientific << minPositiveQ << std::fixed << ", support failures=" << nonpositivePayoffProposals
                  << ", never sd=" << never.sd << " z=" << std::setprecision(3) << never.z
                  << ", always sd=" << always.sd << " z=" << always.z << std::fixed << "\n";
        std::cout << "  pilot maxW/T_ref: " << std::setprecision(3) << pilotMax[0] << ", "
                  << pilotMax[1] << " (theta=" << theta << ") -> activate: "
                  << (actPilot ? "yes" : "no") << "; rho margin criterion (rho>0.93) -> activate: "
                  << (actRho ? "yes" : "no") << "\n";
        const double hNever = std::max(1.0, std::ceil((never.sd * never.sd) / (0.01 * 0.01 * tSrc * tSrc)));
        const double hAlways = std::max(1.0, std::ceil((always.sd * always.sd) / (0.01 * 0.01 * tSrc * tSrc)));
        const double totalNeverUs = fieldUs + (neverWallUs / static_cast<double>(S * H)) * hNever;
        const double totalAlwaysUs = fieldUs + (alwaysWallUs / static_cast<double>(S * H)) * hAlways;
        const double totalRhoUs = setupUs + (actRho ? (alwaysWallUs / (S * H)) * hAlways : (neverWallUs / (S * H)) * hNever);
        std::cout << "  field_setup_us=" << fieldUs << ", M2+rho_extra_us=" << (setupUs - fieldUs)
                  << ", per_history_us off/window=" << (neverWallUs / (S * H)) << "/" << (alwaysWallUs / (S * H))
                  << ", H_1pct off/window=" << hNever << "/" << hAlways
                  << ", total_us off/window/rho_gate=" << totalNeverUs << "/" << totalAlwaysUs << "/" << totalRhoUs << "\n";
        std::cout << "| policy | var*cost | gain vs never |\n";
        std::cout << "|---|---|---|\n";
        std::cout << "| never | " << std::scientific << neverVc << " | " << std::fixed
                  << std::setprecision(2) << 1.0 << " |\n";
        std::cout << "| always | " << std::scientific << alwaysVc << " | " << std::fixed
                  << std::setprecision(2) << neverVc / alwaysVc << " |\n";
        std::cout << "| pilot criterion | " << std::scientific << pilotVc << " | " << std::fixed
                  << std::setprecision(2) << neverVc / pilotVc << " |\n";
        std::cout << "| rho criterion | " << std::scientific << rhoVc << " | " << std::fixed
                  << std::setprecision(2) << neverVc / rhoVc << " |\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- pilot criterion: activate only if BOTH pilot maxW/T_ref exceed theta; the\n";
    std::cout << "  pilot cost (2 x " << (S * Hp) << " histories) is charged to its var*cost.\n";
    std::cout << "- rho criterion: activate if the certified rho at m_cert exceeds 0.93; rho is\n";
    std::cout << "  an ancillary diagnostic; total_us includes its setup cost.\n";
    std::cout << "- var*cost is the sample variance times mean particle steps per history.\n";
    std::cout << "- the window is mean-preserving, so activation cannot bias the estimator.\n";
    return 0;
}
