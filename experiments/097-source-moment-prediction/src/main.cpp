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



#include <fstream>
#include <numeric>
#include <stdexcept>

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


#include <fstream>
#include <stdexcept>

using Rows = std::vector<std::vector<std::pair<int, double>>>;
static std::vector<double> applyRows(const Rows& rows, const std::vector<double>& v) {
    std::vector<double> out(v.size(), 0);
    for (size_t i = 0; i < v.size(); ++i)
        for (const auto& e : rows[i]) out[i] += e.second * v[e.first];
    return out;
}
struct Stats {
    long long n = 0;
    double mean = 0, m2 = 0, m3 = 0, m4 = 0;
    void add(double x) {
        const double old = static_cast<double>(n);
        ++n;
        const double nn = static_cast<double>(n), d = x - mean, dn = d / nn;
        const double t = d * dn * old;
        m4 += t * dn * dn * (nn * nn - 3 * nn + 3) + 6 * dn * dn * m2 - 4 * dn * m3;
        m3 += t * dn * (nn - 2) - 3 * dn * m2;
        m2 += t;
        mean += dn;
    }
    double var() const { return m2 / (n - 1); }
    double varSe() const {
        const double v = var(), nn = static_cast<double>(n);
        return std::sqrt(std::max(0.0, (m4 / nn - (nn - 3) / (nn - 1) * v * v) / nn));
    }
};
static std::vector<double> field(const Model& m, int steps) {
    std::vector<double> f(m.size(), 0), r(m.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, r);
    return f;
}
int main() {
    Model m;
    m.px = m.py = m.pz = true;
    const int N = static_cast<int>(m.size());
    const auto f = field(m, 26), ref = field(m, 500);
    std::vector<double> residualRef(N);
    residual(m, ref, residualRef);
    double refErr = 0;
    for (double v : residualRef) refErr = std::max(refErr, std::fabs(v));
    int failures = 0;
    double minQ = 1;
    for (int z = 1; z <= m.gz; ++z) for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[6]{}, total = 0;
            int st[6]{};
            for (int d = 0; d < 6; ++d) {
                long long o = 0;
                st[d] = stepResolve(m, x, y, z, d, o);
                imp[d] = st[d] == 1 ? f[o] : (st[d] == 0 ? 1 : 0);
                total += imp[d];
            }
            for (int d = 0; d < 6; ++d) if (st[d] >= 0) {
                const double q = total > 0 ? imp[d] / total : 1.0 / 6;
                if (!(q > 0)) ++failures;
                else minQ = std::min(minQ, q);
            }
        }
    if (failures) return 2;
    Rows rows;
    std::vector<double> rhs;
    buildM2(m, f, rows, rhs);
    // Positive test vector for the Collatz upper bound on the spectral radius.
    std::vector<double> w(N, 1);
    for (int it = 0; it < 1000; ++it) {
        const auto q = applyRows(rows, w);
        double scale = 0;
        for (int i = 0; i < N; ++i) scale = std::max(scale, w[i] + q[i]);
        for (int i = 0; i < N; ++i) w[i] = (w[i] + q[i]) / scale;
    }
    const auto qw = applyRows(rows, w);
    double rhoUpper = 0, rhoLower = 1e100;
    for (int i = 0; i < N; ++i) {
        rhoUpper = std::max(rhoUpper, qw[i] / w[i]);
        rhoLower = std::min(rhoLower, qw[i] / w[i]);
    }
    if (!(rhoUpper + 1e-12 < 1)) return 3;
    std::vector<double> u(N, 0);
    int iterations = 0;
    double weightedResidual = 0, absResidual = 0, wMax = 0;
    for (double v : w) wMax = std::max(wMax, v);
    for (; iterations < 10000; ++iterations) {
        const auto qu = applyRows(rows, u);
        weightedResidual = absResidual = 0;
        for (int i = 0; i < N; ++i) {
            const double e = std::fabs(rhs[i] + qu[i] - u[i]);
            weightedResidual = std::max(weightedResidual, e / w[i]);
            absResidual = std::max(absResidual, e);
        }
        if (weightedResidual < 1e-14) break;
        for (int i = 0; i < N; ++i) u[i] = rhs[i] + qu[i];
    }
    if (iterations == 10000) return 4;
    const double bound = wMax * weightedResidual / (1 - rhoUpper - 1e-12);
    constexpr int samples = 500000, perStratum = 200000, budget = 12000;
    const std::array<int, 3> xs = {2, 8, 12};
    std::array<int, 3> idx{};
    double truth = 0, within = 0, second = 0, sumSd = 0;
    std::array<double, 3> vi{};
    for (int j = 0; j < 3; ++j) {
        idx[j] = static_cast<int>(nodeIndex(m, xs[j], 8, 8));
        const int i = idx[j];
        truth += ref[i] / 3;
        vi[j] = std::max(0.0, u[i] - ref[i] * ref[i]);
        within += vi[j] / 3;
        second += u[i] / 3;
        sumSd += std::sqrt(vi[j]);
    }
    const double iidVar = second - truth * truth;
    const double equalVar = within / budget;
    const double neymanVar = sumSd * sumSd / (9 * budget);
    std::cout << std::setprecision(9);
    std::cout << "Exp097 deterministic source variance prediction\n"
              << "reference_residual=" << refErr << " min_q=" << minQ
              << " support_failures=" << failures << "\n"
              << "rho_lower=" << rhoLower << " rho_upper=" << rhoUpper
              << " iterations=" << iterations << " residual=" << absResidual
              << " weighted_residual=" << weightedResidual << " sup_error_bound=" << bound << "\n"
              << "truth=" << truth << " iid_root_variance=" << iidVar
              << " equal_estimator_variance=" << equalVar
              << " neyman_estimator_variance=" << neymanVar << "\n";
    std::mt19937_64 rng(970001ULL);
    std::array<Stats, 3> strata;
    for (int j = 0; j < 3; ++j) {
        for (int n = 0; n < perStratum; ++n) {
            auto s = runHistory(rng, m, f, f, f[idx[j]], 0, 0, xs[j], 8, 8);
            strata[j].add(s.score);
        }
        std::cout << "x=" << xs[j] << " mean_theory/MC=" << ref[idx[j]] << '/' << strata[j].mean
                  << " var_theory/MC=" << vi[j] << '/' << strata[j].var()
                  << " variance_MC_SE=" << strata[j].varSe() << "\n";
    }
    std::vector<std::vector<double>> guides;
    for (int steps : {4, 8, 16, 26}) guides.push_back(field(m, steps));
    guides.push_back(ref);
    std::array<Stats, 5> mc;
    std::array<double, 5> gbar{}, vg{}, cov{}, beta{};
    for (int k = 0; k < 5; ++k) {
        for (int i : idx) gbar[k] += guides[k][i] / 3;
        for (int i : idx) {
            const double dg = guides[k][i] - gbar[k];
            vg[k] += dg * dg / 3;
            cov[k] += dg * (ref[i] - truth) / 3;
        }
        beta[k] = vg[k] > 0 ? cov[k] / vg[k] : 0;
    }
    Stats plain;
    std::uniform_int_distribution<int> pick(0, 2);
    for (int n = 0; n < samples; ++n) {
        const int j = pick(rng), i = idx[j];
        const auto s = runHistory(rng, m, f, f, f[i], 0, 0, xs[j], 8, 8);
        plain.add(s.score);
        for (int k = 0; k < 5; ++k)
            mc[k].add(s.score - beta[k] * (guides[k][i] - gbar[k]));
    }
    std::cout << "iid_var_MC=" << plain.var() << " variance_MC_SE=" << plain.varSe() << "\n";
    const std::array<int, 5> labels = {4, 8, 16, 26, 500};
    for (int k = 0; k < 5; ++k) {
        const double v = iidVar - 2 * beta[k] * cov[k] + beta[k] * beta[k] * vg[k];
        std::cout << "guide_steps=" << labels[k] << " covariance=" << cov[k]
                  << " beta=" << beta[k] << " controlled_var_theory/MC=" << v << '/' << mc[k].var()
                  << " variance_MC_SE=" << mc[k].varSe()
                  << " mean_error=" << mc[k].mean - truth << "\n";
    }
    double equalMC = 0, neymanMC = 0;
    for (const auto& s : strata) {
        equalMC += s.var() / (3 * budget);
        neymanMC += std::sqrt(s.var());
    }
    neymanMC = neymanMC * neymanMC / (9 * budget);
    std::cout << "equal_variance_MC=" << equalMC << " neyman_variance_MC=" << neymanMC << "\n";
}
