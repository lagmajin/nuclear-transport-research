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


#include <fstream>
#include <stdexcept>

static std::uint64_t mixSeed(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
struct Stats {
    int n = 0;
    double mean = 0, m2 = 0, cost = 0;
    void add(double x, double c = 0) {
        ++n;
        const double d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
        cost += c;
    }
    double var() const { return n > 1 ? std::max(0.0, m2 / (n - 1)) : 0; }
    double avgCost() const { return n ? cost / n : 0; }
};
struct Pair {
    Stats fine, coarse;
    double cross = 0;
    void add(double y, double x, double cy, double cx) {
        const double dy = y - fine.mean;
        fine.add(y, cy);
        coarse.add(x, cx);
        cross += dy * (x - coarse.mean);
    }
    double cov() const { return fine.n > 1 ? cross / (fine.n - 1) : 0; }
    double beta() const { return coarse.var() > 0 ? cov() / coarse.var() : 0; }
    double corr() const {
        const double d = std::sqrt(fine.var() * coarse.var());
        return d > 0 ? cov() / d : 0;
    }
};
static std::vector<double> field(const Model& m, int steps) {
    std::vector<double> f(m.size(), 0), r(m.size());
    for (int i = 0; i < steps; ++i) jacobiStep(m, f, r);
    return f;
}
static double minProposal(const Model& m, const std::vector<double>& f, int& failures) {
    double qmin = 1;
    for (int z = 1; z <= m.gz; ++z) for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[6]{}, sum = 0;
            int st[6]{};
            for (int d = 0; d < 6; ++d) {
                long long o = 0;
                st[d] = stepResolve(m, x, y, z, d, o);
                imp[d] = st[d] == 1 ? f[o] : (st[d] == 0 ? 1 : 0);
                sum += imp[d];
            }
            for (int d = 0; d < 6; ++d) if (st[d] >= 0) {
                const double q = sum > 0 ? imp[d] / sum : 1.0 / 6;
                if (!(q > 0)) ++failures;
                else qmin = std::min(qmin, q);
            }
        }
    return qmin;
}
static Pair paired(const Model& m, const std::vector<double>& fine,
                   const std::vector<double>& coarse, int x, int n,
                   std::uint64_t seed) {
    Pair p;
    const auto idx = nodeIndex(m, x, 8, 8);
    for (int i = 0; i < n; ++i) {
        const auto s = mixSeed(seed + static_cast<std::uint64_t>(i));
        std::mt19937_64 ry(s), rx(s);
        const auto y = runHistory(ry, m, fine, fine, fine[idx], 0, 0, x, 8, 8);
        const auto v = runHistory(rx, m, coarse, coarse, coarse[idx], 0, 0, x, 8, 8);
        p.add(y.score, v.score, static_cast<double>(y.cost), static_cast<double>(v.cost));
    }
    return p;
}
static Stats direct(const Model& m, const std::vector<double>& f, int x, int n,
                    std::uint64_t seed) {
    Stats a;
    const auto idx = nodeIndex(m, x, 8, 8);
    for (int i = 0; i < n; ++i) {
        std::mt19937_64 rng(mixSeed(seed + static_cast<std::uint64_t>(i)));
        const auto s = runHistory(rng, m, f, f, f[idx], 0, 0, x, 8, 8);
        a.add(s.score, static_cast<double>(s.cost));
    }
    return a;
}
int main() {
    constexpr int trials = 100, pilotN = 500, baselineN = 12000;
    Model m;
    m.px = m.py = m.pz = true;
    const auto fine = field(m, 26), ref = field(m, 500);
    std::ofstream raw("experiments/093-paired-guide-control/results/exp093-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "coarse_steps,x,trial,beta,pilot_corr,pair_n,coarse_n,pilot_steps,main_steps,estimate,estimated_variance,direct_estimate,direct_variance,direct_steps\n";
    int failures = 0;
    std::cout << std::setprecision(6) << "Exp093 paired guide control variate\n"
              << "fine_steps=26 pilot_pairs=" << pilotN << " baseline_roots=" << baselineN
              << " trials=" << trials << "\n";
    const double fq = minProposal(m, fine, failures);
    std::vector<double> r(ref.size());
    residual(m, ref, r);
    double maxResidual = 0;
    for (double v : r) maxResidual = std::max(maxResidual, std::fabs(v));
    for (int steps : {10, 16, 22}) {
        const auto coarse = field(m, steps);
        const double cq = minProposal(m, coarse, failures);
        for (int x : {4, 8, 12}) {
            const double truth = ref[nodeIndex(m, x, 8, 8)];
            Stats err, errDirect, betaStats, corrStats, cost, directCost, pilotCost, var, varDirect;
            int cover = 0, coverDirect = 0;
            for (int t = 0; t < trials; ++t) {
                const std::uint64_t base = 930000000000ULL
                    + static_cast<std::uint64_t>(steps * 100 + x) * 100000000ULL
                    + static_cast<std::uint64_t>(t) * 100000ULL;
                const Pair pilot = paired(m, fine, coarse, x, pilotN, base);
                const double beta = pilot.beta(), vc = beta * beta * pilot.coarse.var();
                const double vr = std::max(0.0, pilot.fine.var() + vc - 2 * beta * pilot.cov());
                const double cp = pilot.fine.avgCost() + pilot.coarse.avgCost();
                const double cc = pilot.coarse.avgCost();
                const double pcost = pilot.fine.cost + pilot.coarse.cost;
                const double budget = baselineN * pilot.fine.avgCost() - pcost;
                if (!(budget > 0 && cp > 0 && cc > 0)) return 2;
                const double denom = std::sqrt(vr * cp) + std::sqrt(vc * cc);
                int np = 2, nc = 2;
                if (denom > 0) {
                    np = std::max(2, static_cast<int>(std::floor(budget * std::sqrt(vr / cp) / denom)));
                    nc = std::max(2, static_cast<int>(std::floor(budget * std::sqrt(vc / cc) / denom)));
                }
                const Pair p = paired(m, fine, coarse, x, np, base + 10000);
                const Stats c = direct(m, coarse, x, nc, base + 30000);
                // Recompute residual variance from paired moments using the pilot coefficient.
                const double rv = std::max(0.0, p.fine.var() + beta * beta * p.coarse.var() - 2 * beta * p.cov());
                const double est = p.fine.mean - beta * p.coarse.mean + beta * c.mean;
                const double ev = rv / np + beta * beta * c.var() / nc;
                const Stats d = direct(m, fine, x, baselineN, base + 50000);
                const double dv = d.var() / baselineN;
                const double e = est - truth, ed = d.mean - truth;
                const double mainCost = p.fine.cost + p.coarse.cost + c.cost;
                err.add(e * e); errDirect.add(ed * ed);
                betaStats.add(beta); corrStats.add(pilot.corr());
                cost.add(mainCost + pcost); directCost.add(d.cost); pilotCost.add(pcost);
                var.add(ev); varDirect.add(dv);
                const int hit = std::fabs(e) <= 1.96 * std::sqrt(ev);
                const int dhit = std::fabs(ed) <= 1.96 * std::sqrt(dv);
                cover += hit; coverDirect += dhit;
                raw << steps << ',' << x << ',' << t << ',' << beta << ',' << pilot.corr()
                    << ',' << np << ',' << nc << ',' << pcost << ',' << mainCost << ','
                    << est << ',' << ev << ',' << d.mean << ',' << dv << ',' << d.cost << '\n';
            }
            std::cout << "\ncoarse=" << steps << " x=" << x
                      << " min_q=" << std::min(fq, cq) << " support_failures=" << failures
                      << " beta_mean=" << betaStats.mean << " beta_sd=" << std::sqrt(betaStats.var())
                      << " pilot_corr=" << corrStats.mean << "\n"
                      << " rmse_cv/direct=" << std::sqrt(err.mean) << '/' << std::sqrt(errDirect.mean)
                      << " coverage=" << cover << '/' << coverDirect << " of " << trials
                      << " estimated_var=" << var.mean << '/' << varDirect.mean << "\n"
                      << " total_steps=" << cost.mean << '/' << directCost.mean
                      << " pilot_steps=" << pilotCost.mean
                      << " mse_step_gain=" << errDirect.mean * directCost.mean / (err.mean * cost.mean) << "\n";
        }
    }
    std::cout << "reference_residual=" << maxResidual << "\n";
}
