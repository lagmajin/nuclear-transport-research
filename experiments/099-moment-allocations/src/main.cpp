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

static std::uint64_t mixSeed(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
using Clock = std::chrono::steady_clock;
static double ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}
struct Sample {
    Stats s;
    double steps = 0;
};
static Sample sample(const Model& m, const std::vector<double>& f, int x, int n,
                     std::mt19937_64& rng) {
    Sample a;
    const auto i = nodeIndex(m, x, 8, 8);
    for (int j = 0; j < n; ++j) {
        auto w = runHistory(rng, m, f, f, f[i], 0, 0, x, 8, 8);
        a.s.add(w.score);
        a.steps += static_cast<double>(w.cost);
    }
    return a;
}
static std::array<int, 3> allocate(const std::array<double, 3>& variances, int budget) {
    std::array<double, 3> sd{}, rem{};
    double total = 0;
    for (int j = 0; j < 3; ++j) total += sd[j] = std::sqrt(std::max(0.0, variances[j]));
    if (!(total > 0)) return {budget / 3, budget / 3, budget - 2 * (budget / 3)};
    std::array<int, 3> n{};
    int used = 0;
    for (int j = 0; j < 3; ++j) {
        const double ideal = (budget - 6) * sd[j] / total;
        n[j] = 2 + static_cast<int>(std::floor(ideal));
        rem[j] = ideal - std::floor(ideal);
        used += n[j];
    }
    while (used < budget) {
        const int j = static_cast<int>(std::max_element(rem.begin(), rem.end()) - rem.begin());
        ++n[j]; ++used; rem[j] = -1;
    }
    return n;
}
struct Trial {
    double estimate = 0, predicted = 0, estimated = 0, steps = 0, pilotSteps = 0, elapsed = 0, pilotMs = 0, mainMs = 0;
    std::array<int, 3> quota{};
};
struct Aggregate {
    int n = 0, cover = 0;
    double err = 0, mse = 0, predicted = 0, estimated = 0, steps = 0, pilot = 0, elapsed = 0, pilotMs = 0, mainMs = 0;
    std::array<double, 3> quota{};
    void add(const Trial& t, double truth) {
        ++n;
        const double e = t.estimate - truth;
        err += e; mse += e * e; predicted += t.predicted; estimated += t.estimated;
        steps += t.steps; pilot += t.pilotSteps; elapsed += t.elapsed; pilotMs += t.pilotMs; mainMs += t.mainMs;
        cover += std::fabs(e) <= 1.96 * std::sqrt(t.estimated);
        for (int j = 0; j < 3; ++j) quota[j] += t.quota[j];
    }
};
int main() {
    Model m;
    m.px = m.py = m.pz = true;
    const int N = static_cast<int>(m.size());
    const auto commonStart = Clock::now();
    const auto f = field(m, 26);
    const double commonMs = ms(commonStart);
    const auto numericStart = Clock::now();
    const auto ref = field(m, 500);
    std::vector<double> r(N);
    residual(m, ref, r);
    double refErr = 0;
    for (double v : r) refErr = std::max(refErr, std::fabs(v));
    int supportFailures = 0;
    double minQ = 1;
    for (int z = 1; z <= m.gz; ++z) for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            double imp[6]{}, sum = 0;
            int status[6]{};
            for (int d = 0; d < 6; ++d) {
                long long dst = 0;
                status[d] = stepResolve(m, x, y, z, d, dst);
                imp[d] = status[d] == 1 ? f[dst] : (status[d] == 0 ? 1 : 0);
                sum += imp[d];
            }
            for (int d = 0; d < 6; ++d) if (status[d] >= 0) {
                const double q = sum > 0 ? imp[d] / sum : 1.0 / 6;
                if (!(q > 0)) ++supportFailures; else minQ = std::min(minQ, q);
            }
        }
    if (supportFailures) return 2;
    Rows rows;
    std::vector<double> rhs;
    buildM2(m, f, rows, rhs);
    std::vector<double> w(N, 1);
    for (int it = 0; it < 1000; ++it) {
        const auto q = applyRows(rows, w);
        double scale = 0;
        for (int i = 0; i < N; ++i) scale = std::max(scale, w[i] + q[i]);
        for (int i = 0; i < N; ++i) w[i] = (w[i] + q[i]) / scale;
    }
    const auto qw = applyRows(rows, w);
    double rho = 0;
    for (int i = 0; i < N; ++i) rho = std::max(rho, qw[i] / w[i]);
    if (!(rho + 1e-12 < 1)) return 3;
    std::vector<double> u(N, 0);
    int it = 0;
    double wr = 0;
    for (; it < 10000; ++it) {
        const auto qu = applyRows(rows, u);
        wr = 0;
        for (int i = 0; i < N; ++i) wr = std::max(wr, std::fabs(rhs[i] + qu[i] - u[i]) / w[i]);
        if (wr < 1e-14) break;
        for (int i = 0; i < N; ++i) u[i] = rhs[i] + qu[i];
    }
    if (it == 10000) return 4;
    constexpr int budget = 12000, trials = 200;
    const std::array<int, 3> xs = {2, 8, 12};
    std::array<double, 3> vi{};
    double truth = 0;
    for (int j = 0; j < 3; ++j) {
        const auto i = nodeIndex(m, xs[j], 8, 8);
        truth += ref[i] / 3;
        vi[j] = std::max(0.0, u[i] - ref[i] * ref[i]);
    }
    const auto deterministic = allocate(vi, budget);
    const double numericMs = ms(numericStart);
    std::ofstream raw("experiments/099-moment-allocations/results/exp099-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17);
    raw << "method,trial,n2,n8,n12,estimate,predicted_variance,estimated_variance,main_steps,pilot_steps,elapsed_ms,pilot_ms,main_ms\n";
    std::cout << std::setprecision(9) << "Exp099 moment-based source allocation\n"
              << "common_field_ms=" << commonMs << " numeric_setup_ms=" << numericMs
              << " reference_residual=" << refErr << " rho_upper=" << rho
              << " iterations=" << it << " weighted_residual=" << wr
              << " min_q=" << minQ << " support_failures=" << supportFailures << "\n"
              << "deterministic_quota=" << deterministic[0] << '/' << deterministic[1] << '/'
              << deterministic[2] << " truth=" << truth << "\n";
    std::array<Aggregate, 4> agg;
    const std::array<const char*, 4> names = {"equal", "moments", "pilot300", "pilot3000"};
    for (int t = 0; t < trials; ++t) {
        for (int k = 0; k < 4; ++k) {
            const int method = (k + t) % 4;
            const auto start = Clock::now();
            std::mt19937_64 rng(mixSeed(990000000ULL + t * 100ULL + method));
            Trial a;
            a.quota = {budget / 3, budget / 3, budget / 3};
            if (method == 1) a.quota = deterministic;
            if (method >= 2) {
                const int pn = method == 2 ? 300 : 3000;
                std::array<double, 3> pv{};
                for (int j = 0; j < 3; ++j) {
                    const auto p = sample(m, f, xs[j], pn, rng);
                    pv[j] = p.s.var();
                    a.pilotSteps += p.steps;
                }
                a.quota = allocate(pv, budget);
            }
            const auto mainStart = Clock::now();
            if (method >= 2) a.pilotMs = std::chrono::duration<double, std::milli>(mainStart - start).count();
            for (int j = 0; j < 3; ++j) {
                const auto p = sample(m, f, xs[j], a.quota[j], rng);
                a.estimate += p.s.mean / 3;
                a.estimated += p.s.var() / (9 * a.quota[j]);
                a.predicted += vi[j] / (9 * a.quota[j]);
                a.steps += p.steps;
            }
            a.mainMs = ms(mainStart);
            a.elapsed = ms(start);
            agg[method].add(a, truth);
            raw << names[method] << ',' << t << ',' << a.quota[0] << ',' << a.quota[1] << ','
                << a.quota[2] << ',' << a.estimate << ',' << a.predicted << ',' << a.estimated << ','
                << a.steps << ',' << a.pilotSteps << ',' << a.elapsed << ',' << a.pilotMs << ',' << a.mainMs << '\n';
        }
    }
    for (int j = 0; j < 4; ++j) {
        const auto& a = agg[j];
        std::cout << names[j] << " rmse=" << std::sqrt(a.mse / a.n)
                  << " bias=" << a.err / a.n << " predicted_var=" << a.predicted / a.n
                  << " estimated_var=" << a.estimated / a.n << " coverage=" << a.cover << '/' << a.n
                  << " main_steps=" << a.steps / a.n << " pilot_steps=" << a.pilot / a.n
                  << " mean_trial_ms=" << a.elapsed / a.n
                  << " quota_mean=" << a.quota[0] / a.n << '/' << a.quota[1] / a.n << '/'
                  << a.quota[2] / a.n << "\n";
    }
    std::cout << "Equal-variance projections use linear main-work scaling.\n";
    for (int k : {1, 10, 100, 1000}) {
        std::cout << "queries=" << k;
        for (int j = 0; j < 4; ++j) {
            const double scale = agg[j].predicted / agg[0].predicted;
            const double perQuery = (agg[j].pilotMs + scale * agg[j].mainMs) / agg[j].n;
            const double total = commonMs + (j == 1 ? numericMs : 0) + k * perQuery;
            std::cout << " " << names[j] << "_total_ms=" << total;
        }
        std::cout << "\n";
    }
}
