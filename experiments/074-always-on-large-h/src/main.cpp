// Exp074: settle the always-on window trade-off at H x4 and check maxW
// H-dependence over the Exp073 source set (3D 16^3 xyz periodic, m_cert field,
// window W=f [0.1,4]).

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

struct Model {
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

static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}
static inline int stepResolve(const Model& m, int x, int y, int z, int d,
                              long long& outIdx) {
    if (d == 1 && x == m.gx) return 0;
    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
    if (nx < 1) nx = m.gx; else if (nx > m.gx) nx = 1;
    if (ny < 1) ny = m.gy; else if (ny > m.gy) ny = 1;
    if (nz < 1) nz = m.gz; else if (nz > m.gz) nz = 1;
    outIdx = nodeIndex(m, nx, ny, nz);
    return 1;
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

struct CertOut {
    int iters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
    bool decided = false;
    bool accept = false;
};

static CertOut certify(const std::vector<std::vector<std::pair<int, double>>>& rows,
                       int N, std::vector<long double>& x, double decideAt, int itMax,
                       double gapTol = -1.0) {
    CertOut out;
    long double xm = 0.0L;
    for (long double v : x) xm = std::max(xm, std::fabs(v));
    if (!(xm > 0.0L)) { for (long double& v : x) v = 1.0L; xm = 1.0L; }
    for (long double& v : x) v = std::fabs(v) / xm;
    std::vector<long double> y(N, 0.0L);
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
        out.iters = it + 1;
        out.rhoLow = any ? static_cast<double>(lo) : 0.0;
        out.rhoHigh = any ? static_cast<double>(hi) : 0.0;
        if (decideAt > 0.0) {
            if (any && out.rhoHigh <= decideAt) { out.decided = true; out.accept = true; break; }
            if (any && out.rhoLow >= decideAt) { out.decided = true; out.accept = false; break; }
        }
        if (gapTol > 0.0 && any && (hi - lo) <= static_cast<long double>(gapTol) * hi) break;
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

struct CertScan {
    int mPos = -1, mCert = -1;
    long long iters = 0, tightIters = 0;
    double rhoLow = 0.0, rhoHigh = 0.0;
};

static CertScan certScan(const Model& m, double rhoTol) {
    const int N = static_cast<int>(m.size());
    CertScan out;
    std::vector<double> f(N, 0.0), R(N, 0.0);
    std::vector<long double> xd(N, 1.0L);
    int nextCheck = -1;
    double prevHi = std::numeric_limits<double>::infinity();
    const int cap = 64 * m.gx + 256;
    for (int k = 1; k <= cap; ++k) {
        jacobiStep(m, f, R);
        if (out.mPos < 0) {
            bool allPos = true;
            for (double v : f)
                if (!(v > 0.0)) { allPos = false; break; }
            if (allPos) {
                out.mPos = k;
                nextCheck = std::max(k + 1, static_cast<int>(std::ceil(1.25 * k)));
            }
        }
        if (out.mPos >= 0 && k == nextCheck) {
            std::vector<std::vector<std::pair<int, double>>> rows;
            std::vector<double> rhs;
            buildM2(m, f, rows, rhs);
            CertOut used;
            if (prevHi < 1.20) {
                std::vector<long double> xp(f.begin(), f.end());
                CertOut cp = certify(rows, N, xp, rhoTol, 40);
                out.iters += cp.iters;
                if (cp.decided) { used = cp; xd = xp; }
                else {
                    CertOut cw = certify(rows, N, xd, rhoTol, 20000);
                    out.iters += cw.iters;
                    used = cw;
                }
            } else {
                CertOut cw = certify(rows, N, xd, rhoTol, 20000);
                out.iters += cw.iters;
                used = cw;
            }
            prevHi = used.rhoHigh;
            if (used.decided && used.accept) {
                out.mCert = k;
                CertOut tight = certify(rows, N, xd, -1.0, 4000, 1e-2);
                out.tightIters = tight.iters;
                out.rhoLow = tight.rhoLow;
                out.rhoHigh = tight.rhoHigh;
                break;
            }
            nextCheck = std::max(k + 1, static_cast<int>(std::ceil(k * 1.25)));
        }
    }
    return out;
}

struct WalkOut { double score = 0.0; long long cost = 0; };

static WalkOut runHistory(std::mt19937_64& rng, const Model& m,
                          const std::vector<double>& I, const std::vector<double>& W,
                          double wRef, double alpha, double beta, int sx, int sy, int sz) {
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
                if (q < 1e-12) q = 1e-12;
                if (q > 1.0 - 1e-12) q = 1.0 - 1e-12;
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
                    if (U(rng) >= ps) break;
                    w /= ps;
                }
            }
            p.x = nx; p.y = ny; p.z = nz; p.w = w;
        }
    }
    return out;
}

struct McOut { double sd = 0.0, cost = 0.0, vc = 0.0, maxW = 0.0, z = 0.0, ratio = 0.0; };

static McOut runMc(const Model& m, const std::vector<double>& F,
                   const std::vector<double>& W, const std::vector<int>& src,
                   int S, long long H, std::uint64_t seedBase, double tSrc,
                   double varTh, double alpha, double beta) {
    McOut out;
    long double mean = 0.0L, M2acc = 0.0L;
    long long n = 0, cost = 0;
    double maxW = 0.0;
    std::uniform_int_distribution<int> pickSrc(0, static_cast<int>(src.size()) - 1);
    for (int si = 0; si < S; ++si) {
        std::mt19937_64 rng(seedBase + 101ULL * (si + 1));
        for (long long h = 0; h < H; ++h) {
            const int start = src[pickSrc(rng)];
            const double wRef = W[start];
            WalkOut wo = runHistory(rng, m, F, W, wRef, alpha, beta,
                                    start % m.gx + 1, (start / m.gx) % m.gy + 1,
                                    start / (m.gx * m.gy) + 1);
            cost += wo.cost;
            maxW = std::max(maxW, wo.score);
            ++n;
            long double d = static_cast<long double>(wo.score) - mean;
            mean += d / static_cast<long double>(n);
            M2acc += d * (static_cast<long double>(wo.score) - mean);
        }
    }
    const long double varS = (n > 1) ? M2acc / static_cast<long double>(n - 1) : 0.0L;
    out.sd = std::sqrt(static_cast<double>(varS));
    out.z = static_cast<double>((mean - tSrc) /
                                std::sqrt(varS / static_cast<long double>(n)));
    out.cost = static_cast<double>(cost) / n;
    out.vc = static_cast<double>(varS) * out.cost;
    out.maxW = maxW;
    out.ratio = (varTh > 0.0) ? std::sqrt(static_cast<double>(varS) / varTh) : 0.0;
    return out;
}

int main() {
    const int g = 16;
    const int S = 5;
    const long long H1 = 10000, H4 = 40000;
    const std::uint64_t baseSeed = 20261223ULL;
    const double rhoTol = 0.95;
    const double alpha = 0.1, beta = 4.0;

    std::cout << "Exp074: always-on window trade-off at H x4 and maxW H-dependence (3D periodic)\n";
    std::cout << "3D 16x16x16 xyz periodic, field at m_cert, window W=f [0.1,4], S=" << S
              << " x H=10k and 40k per source and variant\n";
    std::cout << std::setprecision(6) << std::fixed;

    Model m;
    m.gx = g; m.gy = g; m.gz = g; m.dirs = 6; m.bx = 10; m.b = 0.15;
    const int N = static_cast<int>(m.size());

    CertScan cs = certScan(m, rhoTol);
    std::vector<double> F(N, 0.0), R(N, 0.0);
    for (int k = 0; k < cs.mCert; ++k) jacobiStep(m, F, R);

    // exact adjoint T and second moment u
    std::vector<double> AT(static_cast<size_t>(N) * N, 0.0), bvec(N, 0.0);
    auto atT = [&](int i, int j) -> double& { return AT[static_cast<size_t>(i) * N + j]; };
    for (int z = 1; z <= g; ++z)
        for (int y = 1; y <= g; ++y)
            for (int x = 1; x <= g; ++x) {
                int i = nodeIndex(m, x, y, z);
                double si = m.s(x, y);
                atT(i, i) = 1.0;
                for (int d = 0; d < 6; ++d) {
                    long long o = 0;
                    const int st = stepResolve(m, x, y, z, d, o);
                    if (st == 1) atT(i, static_cast<int>(o)) -= si / 6.0;
                    else if (st == 0) bvec[i] += si / 6.0;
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
    std::vector<double> u = solveLinear(N, A2, rhs);

    std::cout << "\nm_pos=" << cs.mPos << ", m_cert=" << cs.mCert << " (certified ["
              << std::scientific << std::setprecision(4) << cs.rhoLow << ","
              << cs.rhoHigh << "])" << std::fixed << "\n";

    struct Src { std::string name; int kind, x0, side; };  // kind 0 point, 1 plane, 2 cube, 3 volume
    const std::vector<Src> srcs = {
        {"point x=1", 0, 1, 0}, {"point x=4", 0, 4, 0}, {"point x=8", 0, 8, 0},
        {"point x=12", 0, 12, 0}, {"point x=16", 0, 16, 0}, {"plane x=1", 1, 1, 0},
        {"cube 2^3", 2, 0, 2}, {"cube 4^3", 2, 0, 4}, {"cube 8^3", 2, 0, 8},
        {"volume uniform", 3, 0, 0},
    };

    std::cout << "\n| source | T_src | vc 比 H=10k | vc 比 H=40k | maxW/T an 10k | an 40k | win 10k | win 40k |\n";
    std::cout << "|---|---|---|---|---|---|---|---|\n";
    std::vector<std::pair<double, double>> corr;   // (log10 T_src, log10 vc ratio)
    std::vector<std::pair<double, double>> corr2;  // (log10 relvar, log10 vc ratio)
    double gm1 = 1.0, gm4 = 1.0;
    for (const Src& s : srcs) {
        std::vector<int> srcNodes;
        if (s.kind == 0) srcNodes.push_back(nodeIndex(m, s.x0, g / 2, g / 2));
        else if (s.kind == 1) { for (int z = 1; z <= g; ++z) for (int y = 1; y <= g; ++y) srcNodes.push_back(nodeIndex(m, s.x0, y, z)); }
        else if (s.kind == 2) {
            const int lo = g / 2 - s.side / 2 + 1;
            for (int z = lo; z < lo + s.side; ++z)
                for (int y = lo; y < lo + s.side; ++y)
                    for (int x = lo; x < lo + s.side; ++x) srcNodes.push_back(nodeIndex(m, x, y, z));
        } else { for (int i = 0; i < N; ++i) srcNodes.push_back(i); }
        const double pSrc = 1.0 / static_cast<double>(srcNodes.size());
        double tSrc = 0.0, uSrc = 0.0;
        for (int i : srcNodes) { tSrc += pSrc * T[i]; uSrc += pSrc * u[i]; }
        const double varTh = std::max(0.0, uSrc - tSrc * tSrc);
        McOut an = runMc(m, F, F, srcNodes, S, H1, baseSeed, tSrc, varTh, 0.0, 0.0);
        McOut wi = runMc(m, F, F, srcNodes, S, H1, baseSeed, tSrc, varTh, alpha, beta);
        McOut an4 = runMc(m, F, F, srcNodes, S, H4, baseSeed, tSrc, varTh, 0.0, 0.0);
        McOut wi4 = runMc(m, F, F, srcNodes, S, H4, baseSeed, tSrc, varTh, alpha, beta);
        corr.push_back({std::log10(std::max(tSrc, 1e-300)), std::log10(wi4.vc / an4.vc)});
        corr2.push_back({std::log10(std::max(varTh / (tSrc * tSrc), 1e-300)), std::log10(wi4.vc / an4.vc)});
        gm1 *= wi.vc / an.vc;
        gm4 *= wi4.vc / an4.vc;
        std::cout << "| " << s.name << " | " << std::scientific << std::setprecision(4)
                  << tSrc << std::fixed << " | " << std::setprecision(3) << wi.vc / an.vc
                  << " | " << wi4.vc / an4.vc << " | " << std::scientific
                  << std::setprecision(3) << an.maxW / tSrc << " | " << an4.maxW / tSrc
                  << " | " << wi.maxW / tSrc << " | " << wi4.maxW / tSrc << std::fixed
                  << " |\n";
    }
    {
        const double nSrc = static_cast<double>(srcs.size());
        std::cout << "\ngeometric mean vc ratio over sources: H=10k "
                  << std::setprecision(3) << std::pow(gm1, 1.0 / nSrc) << ", H=40k "
                  << std::pow(gm4, 1.0 / nSrc) << "\n";
    }

    // Pearson correlations of log10(vc ratio) with cheap source-side indicators
    auto pearson = [](const std::vector<std::pair<double, double>>& v) {
        const int n = static_cast<int>(v.size());
        double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
        for (const auto& p : v) {
            sx += p.first; sy += p.second;
            sxx += p.first * p.first; syy += p.second * p.second;
            sxy += p.first * p.second;
        }
        return (n * sxy - sx * sy) / std::sqrt((n * sxx - sx * sx) * (n * syy - sy * sy));
    };
    std::cout << "\nPearson r(log10 T_src, log10 vc ratio) = " << std::setprecision(3)
              << pearson(corr) << " over " << corr.size() << " sources\n";
    std::cout << "Pearson r(log10 relvar, log10 vc ratio) = " << pearson(corr2) << "\n";
    {
        int help = 0, total = 0;
        for (const auto& p : corr) {
            ++total;
            if (p.second < 0.0) ++help;
        }
        std::cout << "window helps (vc ratio<1) in " << help << "/" << total << " sources\n";
    }

    std::cout << "\n=== notes ===\n";
    std::cout << "- m_cert is source-independent; T_src = E_src[T] is available from the adjoint\n";
    std::cout << "  field at the source nodes (cheap source-side indicator).\n";
    std::cout << "- an = analog, win = window; vc 比 = window/analog var*cost.\n";
    return 0;
}
