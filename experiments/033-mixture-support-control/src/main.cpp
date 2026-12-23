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
    std::vector<int> bx;
    double b;
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        for (int xx : bx) if (x == xx) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};
static int IDXg(int x, int y, int gx) { return (y - 1) * gx + (x - 1); }

static void jacobiEigen(int n,
                        std::vector<std::vector<double>> A,
                        std::vector<double>& lam,
                        std::vector<std::vector<double>>& vec) {
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += A[p][q] * A[p][q];
        if (off < 1e-28) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p][q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[p][p], aqq = A[q][q];
                double theta = (app - aqq) / (2.0 * apq);
                double t;
                if (theta >= 0.0) t = -1.0 / (theta + std::sqrt(1.0 + theta * theta));
                else t = 1.0 / (-theta + std::sqrt(1.0 + theta * theta));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    double akp = A[k][p], akq = A[k][q];
                    A[k][p] = A[p][k] = c * akp - s * akq;
                    A[k][q] = A[q][k] = s * akp + c * akq;
                }
                A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                A[p][q] = A[q][p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    lam.assign(n, 0.0);
    for (int i = 0; i < n; ++i) lam[i] = A[i][i];
    vec.assign(n, std::vector<double>(n, 0.0));
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i) vec[k][i] = V[i][k];
}

struct Basis {
    std::vector<double> lam, kappa, b;
    std::vector<std::vector<double>> vec;
};
static Basis buildBasis(const std::vector<double>& sY) {
    const int n = static_cast<int>(sY.size());
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        M[i][i] = 4.0 / sY[i];
        if (i > 0) M[i][i - 1] = -1.0;
        if (i + 1 < n) M[i][i + 1] = -1.0;
    }
    std::vector<double> lam;
    std::vector<std::vector<double>> vec;
    jacobiEigen(n, M, lam, vec);
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](int a, int b) { return lam[a] < lam[b]; });
    Basis B;
    B.lam.resize(n);
    B.kappa.resize(n);
    B.b.resize(n);
    B.vec.assign(n, std::vector<double>(n, 0.0));
    for (int m = 0; m < n; ++m) {
        int k = order[m];
        B.lam[m] = lam[k];
        B.kappa[m] = std::acosh(lam[k] / 2.0);
        double sum = 0.0;
        for (int i = 0; i < n; ++i) { B.vec[m][i] = vec[k][i]; sum += vec[k][i]; }
        B.b[m] = sum;
    }
    return B;
}
static std::vector<double> buildField(const Basis& B, int K, int gx, int gy) {
    std::vector<double> I(gx * gy, 0.0);
    for (int y = 1; y <= gy; ++y)
        for (int x = 1; x <= gx; ++x) {
            double val = 0.0;
            for (int m = 0; m < K; ++m) {
                double kk = B.kappa[m];
                val += B.vec[m][y - 1] * B.b[m] * std::sinh(kk * x) / std::sinh(kk * (gx + 1));
            }
            I[IDXg(x, y, gx)] = val;
        }
    return I;
}
static std::vector<double> solveDense2(const ModelG& m) {
    int N = m.gx * m.gy;
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= m.gy; ++y)
        for (int x = 1; x <= m.gx; ++x) {
            int i = IDXg(x, y, m.gx);
            double si = m.s(x, y);
            A[i][i] = 1.0;
            if (x > 1) A[i][IDXg(x - 1, y, m.gx)] -= si / 4.0;
            if (x == m.gx) b[i] += si / 4.0;
            else A[i][IDXg(x + 1, y, m.gx)] -= si / 4.0;
            if (y > 1) A[i][IDXg(x, y - 1, m.gx)] -= si / 4.0;
            if (y < m.gy) A[i][IDXg(x, y + 1, m.gx)] -= si / 4.0;
        }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < N; ++r)
            if (std::fabs(A[r][col]) > best) { best = std::fabs(A[r][col]); piv = r; }
        if (piv != col) { std::swap(A[piv], A[col]); std::swap(b[piv], b[col]); }
        if (std::fabs(A[col][col]) < 1e-15) continue;
        for (int r = col + 1; r < N; ++r) {
            double factor = A[r][col] / A[col][col];
            if (factor == 0.0) continue;
            for (int c = col; c < N; ++c) A[r][c] -= factor * A[col][c];
            b[r] -= factor * b[col];
        }
    }
    std::vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < N; ++j) sum -= A[i][j] * x[j];
        if (std::fabs(A[i][i]) > 1e-15) x[i] = sum / A[i][i];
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
static double maxF(const std::vector<double>& I) {
    double mx = 0.0;
    for (double v : I) mx = std::max(mx, v);
    return mx;
}

// ---- Optimized MG (same as Exp031/032) ----
struct SparseRows { std::vector<std::vector<std::pair<int, double>>> rows; };
struct MG {
    int nlev = 0;
    std::vector<int> sz, nn;
    std::vector<SparseRows> Lop;
    std::vector<std::vector<double>> diag;
    struct WS { std::vector<double> e, r, Le, rc; };
    std::vector<WS> ws;
    std::vector<double> rhs0;
};
static void prolongAdd(int fineSide, const std::vector<double>& ec, std::vector<double>& ef) {
    int cs = fineSide / 2;
    for (int y = 0; y < fineSide; ++y)
        for (int x = 0; x < fineSide; ++x)
            ef[y * fineSide + x] += 0.5 * ec[(y / 2) * cs + (x / 2)];
}
static void restrictF(int fineSide, const std::vector<double>& rf, int coarseSide,
                      std::vector<double>& rc) {
    std::fill(rc.begin(), rc.end(), 0.0);
    for (int y = 0; y < fineSide; ++y)
        for (int x = 0; x < fineSide; ++x)
            rc[(y / 2) * coarseSide + (x / 2)] += 0.5 * rf[y * fineSide + x];
}
static void applyL(const ModelG& m, const MG& mg, int level,
                   const std::vector<double>& v, std::vector<double>& out) {
    int side = mg.sz[level], n = mg.nn[level];
    if (level == 0) {
        for (int y0 = 0; y0 < side; ++y0)
            for (int x0 = 0; x0 < side; ++x0) {
                int i = y0 * side + x0;
                double sum = 0.0;
                if (x0 > 0) sum += v[y0 * side + (x0 - 1)];
                if (x0 < side - 1) sum += v[y0 * side + (x0 + 1)];
                if (y0 > 0) sum += v[(y0 - 1) * side + x0];
                if (y0 < side - 1) sum += v[(y0 + 1) * side + x0];
                out[i] = v[i] - (m.s(x0 + 1, y0 + 1) / 4.0) * sum;
            }
    } else {
        const auto& rows = mg.Lop[level].rows;
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (const auto& pr : rows[i]) s += pr.second * v[pr.first];
            out[i] = s;
        }
    }
}
static MG buildMG(const ModelG& m) {
    MG mg;
    int side = m.gx;
    int nlev = 0;
    for (int s = side; s >= 1; s >>= 1) ++nlev;
    mg.nlev = nlev;
    mg.sz.resize(nlev);
    mg.nn.resize(nlev);
    for (int k = 0; k < nlev; ++k) { mg.sz[k] = side >> k; mg.nn[k] = mg.sz[k] * mg.sz[k]; }
    mg.Lop.resize(nlev);
    mg.diag.resize(nlev);
    mg.ws.resize(nlev);
    mg.diag[0].assign(mg.nn[0], 1.0);
    for (int k = 0; k < nlev; ++k) {
        mg.ws[k].e.assign(mg.nn[k], 0.0);
        mg.ws[k].r.assign(mg.nn[k], 0.0);
        mg.ws[k].Le.assign(mg.nn[k], 0.0);
        if (k + 1 < nlev) mg.ws[k].rc.assign(mg.nn[k + 1], 0.0);
    }
    mg.rhs0.assign(mg.nn[0], 0.0);
    for (int level = 1; level < nlev; ++level) {
        int nf = mg.nn[level - 1], nc = mg.nn[level];
        int sf = mg.sz[level - 1], sc = mg.sz[level];
        mg.Lop[level].rows.assign(nc, {});
        std::vector<double> ef(nf, 0.0), q(nf, 0.0), rc(nc, 0.0);
        for (int b = 0; b < nc; ++b) {
            std::fill(ef.begin(), ef.end(), 0.0);
            int cx = b % sc, cy = b / sc;
            ef[(2 * cy + 0) * sf + (2 * cx + 0)] += 0.5;
            ef[(2 * cy + 0) * sf + (2 * cx + 1)] += 0.5;
            ef[(2 * cy + 1) * sf + (2 * cx + 0)] += 0.5;
            ef[(2 * cy + 1) * sf + (2 * cx + 1)] += 0.5;
            applyL(m, mg, level - 1, ef, q);
            restrictF(sf, q, sc, rc);
            for (int i = 0; i < nc; ++i)
                if (std::fabs(rc[i]) > 1e-13) mg.Lop[level].rows[i].push_back({b, rc[i]});
        }
        mg.diag[level].assign(nc, 0.0);
        for (int i = 0; i < nc; ++i) {
            double dg = 0.0;
            for (const auto& pr : mg.Lop[level].rows[i]) if (pr.first == i) dg = pr.second;
            mg.diag[level][i] = dg;
        }
    }
    return mg;
}
static void smoothLevel(const ModelG& m, MG& mg, int level, std::vector<double>& e,
                        const std::vector<double>& rhs, double omega, int nu) {
    int n = mg.nn[level];
    for (int it = 0; it < nu; ++it) {
        applyL(m, mg, level, e, mg.ws[level].Le);
        for (int i = 0; i < n; ++i)
            e[i] += omega * (rhs[i] - mg.ws[level].Le[i]) / mg.diag[level][i];
    }
}
static void vcycle(const ModelG& m, MG& mg, int level, const std::vector<double>& rhs,
                   std::vector<double>& e, double omega, int nu) {
    int n = mg.nn[level];
    if (level == mg.nlev - 1) { e[0] = rhs[0] / mg.diag[level][0]; return; }
    for (int i = 0; i < n; ++i) e[i] = 0.0;
    smoothLevel(m, mg, level, e, rhs, omega, nu);
    applyL(m, mg, level, e, mg.ws[level].Le);
    for (int i = 0; i < n; ++i) mg.ws[level].r[i] = rhs[i] - mg.ws[level].Le[i];
    restrictF(mg.sz[level], mg.ws[level].r, mg.sz[level + 1], mg.ws[level].rc);
    vcycle(m, mg, level + 1, mg.ws[level].rc, mg.ws[level + 1].e, omega, nu);
    prolongAdd(mg.sz[level], mg.ws[level + 1].e, e);
    smoothLevel(m, mg, level, e, rhs, omega, nu);
}
static void mgApply(const ModelG& m, MG& mg, std::vector<double>& f, double omega, int nu) {
    residualBuf(m, f, mg.rhs0);
    for (size_t i = 0; i < mg.rhs0.size(); ++i) mg.rhs0[i] = -mg.rhs0[i];
    vcycle(m, mg, 0, mg.rhs0, mg.ws[0].e, omega, nu);
    for (size_t i = 0; i < f.size(); ++i) f[i] += mg.ws[0].e[i];
}

// ---- Sampling trials returning score and path weight w ----
struct Sample { double score; double w; };
static Sample icSample(std::mt19937_64& rng, const ModelG& m, int x0, int y0, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = x0, y = y0;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= m.s(x, y);
        int dir = static_cast<int>(U(rng) * 4.0);
        if (dir > 3) dir = 3;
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
static Sample dirMixSample(std::mt19937_64& rng, const ModelG& m, int x0, int y0,
                           const std::vector<double>& I, double eta, long long& coll) {
    const double q0 = 0.25;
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
        double sumPos = 0.0;
        for (int d = 0; d < 4; ++d) {
            if (imp[d] < 0.0) imp[d] = 0.0;
            sumPos += imp[d];
        }
        double q[4];
        if (sumPos > 0.0) {
            for (int d = 0; d < 4; ++d)
                q[d] = (1.0 - eta) * (imp[d] / sumPos) + eta * q0;
        } else {
            for (int d = 0; d < 4; ++d) q[d] = q0;
        }
        double qsum = 0.0;
        for (int d = 0; d < 4; ++d) qsum += q[d];
        double r = U(rng) * qsum;
        double cum = 0.0;
        int dir = 3;
        for (int d = 0; d < 4; ++d) {
            cum += q[d];
            if (r < cum) { dir = d; break; }
        }
        double qd = q[dir];
        if (qd <= 0.0) qd = 1e-300;
        w *= q0 / qd;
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

// min q over positive-payoff transitions (interior moves and right exit)
static double supportMinQ(const ModelG& m, const std::vector<double>& I,
                          double eta, bool mix) {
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
            double q[4];
            if (mix) {
                if (sumPos > 0.0) {
                    for (int d = 0; d < 4; ++d)
                        q[d] = (1.0 - eta) * (imp[d] / sumPos) + eta * 0.25;
                } else {
                    for (int d = 0; d < 4; ++d) q[d] = 0.25;
                }
            } else {
                if (sumPos > 0.0) {
                    for (int d = 0; d < 4; ++d) q[d] = imp[d] / sumPos;
                } else {
                    for (int d = 0; d < 4; ++d) q[d] = 0.25;
                }
            }
            for (int d = 0; d < 4; ++d)
                if (req[d]) minQ = std::min(minQ, q[d]);
        }
    return minQ;
}

int main() {
    volatile double sink = 0.0;
    const double omega = 0.7;
    const int nu = 1;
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

    std::cout << "Exp033: transition-probability mixture q=(1-eta)qg+eta*q0 for support (Issue #1)\n";
    std::cout << "omega=" << omega << " nu=" << nu << " S=" << S << " seeds, H=" << H
              << " histories/seed (pooled " << (S * H) << "), baseSeed=" << baseSeed << "\n";
    std::cout << "32x32 layered + barrier column (x=20, b=0.15), source (16,16)\n";
    std::cout << std::setprecision(6) << std::fixed;

    const int g = 32;
    ModelG m;
    m.gx = g;
    m.gy = g;
    m.bx = {g * 5 / 8};
    m.b = 0.15;
    int sx = g / 2, sy = g / 2;
    int N = g * g;

    double denseUs = timeFn([&]() { auto x = solveDense2(m); return x[0]; }, 2);
    std::vector<double> T = solveDense2(m);
    double tRef = T[IDXg(sx, sy, g)];
    std::cout << "T_ref=" << std::scientific << std::setprecision(6) << tRef
              << std::fixed << ", dense solve setup=" << denseUs << " us\n";

    std::vector<double> sYavg(g, 0.0);
    for (int y = 1; y <= g; ++y) {
        double sum = 0.0;
        for (int x = 1; x <= g; ++x) sum += m.s(x, y);
        sYavg[y - 1] = sum / g;
    }
    double basisUs = timeFn([&]() {
        Basis Bb = buildBasis(sYavg);
        auto f = buildField(Bb, g, g, g);
        return f[0];
    }, 10);
    Basis B = buildBasis(sYavg);
    std::vector<double> I0 = buildField(B, g, g, g);

    MG mg;
    double setupMG = timeFn([&]() {
        mg = buildMG(m);
        return static_cast<double>(mg.nn[0]);
    }, 2);

    // convergence scans (as Exp032) for mNeed/cNeed and fields
    const int maxJ = 256, maxC = 32;
    std::vector<double> f = I0, R(N, 0.0);
    std::vector<double> errJ(maxJ + 1, 0.0), errM(maxC + 1, 0.0), minM(maxC + 1, 0.0);
    std::vector<int> npM(maxC + 1, 0);
    std::vector<std::vector<double>> fieldsM(maxC + 1);
    std::vector<double> jacF1e4, mgF1e4;
    for (int s = 1; s <= maxJ; ++s) {
        residualBuf(m, f, R);
        for (int i = 0; i < N; ++i) f[i] -= R[i];
        errJ[s] = maxErr(f, T);
        if (jacF1e4.empty() && errJ[s] < 1e-4) jacF1e4 = f;
    }
    f = I0;
    for (int c = 1; c <= maxC; ++c) {
        mgApply(m, mg, f, omega, nu);
        errM[c] = maxErr(f, T);
        minM[c] = minF(f);
        int np = 0;
        for (double v : f) if (v <= 0.0) ++np;
        npM[c] = np;
        fieldsM[c] = f;
        if (mgF1e4.empty() && errM[c] < 1e-4) mgF1e4 = f;
    }
    double jacStepUs = timeFn([&]() {
        residualBuf(m, f, R);
        for (int i = 0; i < N; ++i) f[i] -= R[i];
        return f[0];
    }, 500);
    std::vector<double> fm = I0;
    double mgCycleUs = timeFn([&]() { mgApply(m, mg, fm, omega, nu); return fm[0]; }, 200);

    int jm3 = -1, jm4 = -1, jm6 = -1, mc3 = -1, mc4 = -1, mc6 = -1;
    for (int s = 1; s <= maxJ; ++s) {
        if (jm3 < 0 && errJ[s] < 1e-3) jm3 = s;
        if (jm4 < 0 && errJ[s] < 1e-4) jm4 = s;
        if (jm6 < 0 && errJ[s] < 1e-6) jm6 = s;
    }
    for (int c = 1; c <= maxC; ++c) {
        if (mc3 < 0 && errM[c] < 1e-3) mc3 = c;
        if (mc4 < 0 && errM[c] < 1e-4) mc4 = c;
        if (mc6 < 0 && errM[c] < 1e-6) mc6 = c;
    }
    int cpos = 0;
    for (int c = 1; c <= mc4; ++c) if (npM[c] == 0) cpos = c;

    std::vector<double> mgF = mgF1e4.empty() ? f : mgF1e4;
    std::vector<double> jacF = jacF1e4.empty() ? T : jacF1e4;
    double maxMg = maxF(mgF);
    std::vector<double> Ffloor = mgF;
    for (int i = 0; i < N; ++i) Ffloor[i] = std::max(Ffloor[i], 0.001 * maxMg);
    double maxI0 = maxF(I0), minI0 = minF(I0);
    std::vector<double> e(N), Fdamp(N);
    for (int i = 0; i < N; ++i) e[i] = mgF[i] - I0[i];
    double eps = std::min(0.001 * maxI0, 0.5 * minI0);
    double alpha = 1.0;
    for (int i = 0; i < N; ++i)
        if (e[i] < -1e-300) alpha = std::min(alpha, (I0[i] - eps) / (-e[i]));
    alpha = std::max(0.0, std::min(1.0, alpha));
    for (int i = 0; i < N; ++i) Fdamp[i] = I0[i] + alpha * e[i];
    std::vector<double> Fcpos = (cpos > 0) ? fieldsM[cpos] : I0;

    std::cout << "\n=== base field MG(1e-4) (c=" << mc4 << ") ===\n";
    std::cout << "MG setup=" << setupMG << " us, Jacobi step=" << jacStepUs
              << " us, V-cycle=" << mgCycleUs << " us (" << (mgCycleUs / jacStepUs)
              << " step units)\n";
    std::cout << "basis+field(yavg) setup=" << basisUs << " us\n";
    std::cout << "MG per-cycle c=1..8 (err, min, nonpos):";
    for (int c = 1; c <= 8 && c <= maxC; ++c)
        std::cout << " [" << c << " " << std::scientific << std::setprecision(2)
                  << errM[c] << " " << minM[c] << std::fixed << " np" << npM[c] << "]";
    std::cout << std::fixed << std::setprecision(6) << "  cpos=" << cpos << "\n";
    std::cout << "field diagnostics:\n";
    std::cout << "| field | max|I-T| | minRaw | nonpos |\n|---|---|---|---|\n";
    struct FC { std::string name; const std::vector<double>* F; };
    std::vector<FC> fcs = {
        {"yavg(I0)", &I0}, {"MG(1e-4)", &mgF}, {"Jacobi(1e-4)", &jacF},
        {"MG-floor0.1%", &Ffloor},
        {"MG-damped(alpha=" + std::to_string(alpha) + ")", &Fdamp},
        {"MG-cpos(c=" + std::to_string(cpos) + ")", &Fcpos},
    };
    for (const FC& fc : fcs) {
        int np = 0;
        for (double v : *fc.F) if (v <= 0.0) ++np;
        std::cout << "| " << fc.name << " | " << std::scientific << std::setprecision(3)
                  << maxErr(*fc.F, T) << " | " << minF(*fc.F) << std::fixed
                  << std::setprecision(6) << " | " << np << " |\n";
    }

    // support check: min q over positive-payoff transitions
    std::cout << "\nsupport check (min q over positive-payoff transitions; q>0 required):\n";
    struct SC { std::string name; const std::vector<double>* F; double eta; bool mix; };
    std::vector<SC> scs = {
        {"yavg", &I0, 0.0, false},
        {"MG-naive(clamp)", &mgF, 0.0, false},
        {"MG-floor0.1%", &Ffloor, 0.0, false},
        {"MG-damped", &Fdamp, 0.0, false},
        {"MG-cpos", &Fcpos, 0.0, false},
        {"MG-mix eta=0.001", &mgF, 0.001, true},
        {"MG-mix eta=0.01", &mgF, 0.01, true},
        {"MG-mix eta=0.05", &mgF, 0.05, true},
        {"Jacobi(1e-4)", &jacF, 0.0, false},
        {"exact", &T, 0.0, false},
    };
    std::cout << "| field/method | min q | support |\n|---|---|---|\n";
    for (const SC& sc : scs) {
        double mq = supportMinQ(m, *sc.F, sc.eta, sc.mix);
        std::cout << "| " << sc.name << " | " << std::scientific << std::setprecision(3)
                  << mq << std::fixed << std::setprecision(6) << " | "
                  << (mq > 0.0 ? "OK" : "FAIL") << " |\n";
    }

    // amortization / crossover K
    std::cout << "\nsetup amortization (grid 32x32):\n";
    std::cout << "| target | Jacobi m | Jacobi us/field | MG c | MG us/field | crossover K (measured setup) | crossover K (setup=1508us) |\n";
    std::cout << "|---|---|---|---|---|---|---|\n";
    int jms[3] = {jm3, jm4, jm6};
    int mcs[3] = {mc3, mc4, mc6};
    double tols[3] = {1e-3, 1e-4, 1e-6};
    for (int ti = 0; ti < 3; ++ti) {
        double jc = jms[ti] * jacStepUs;
        double mc = mcs[ti] * mgCycleUs;
        double crossM = (jc > mc) ? setupMG / (jc - mc) : -1.0;
        double cross1508 = (jc > mc) ? 1508.0 / (jc - mc) : -1.0;
        std::cout << "| " << std::scientific << std::setprecision(1) << tols[ti]
                  << std::fixed << std::setprecision(6) << " | " << jms[ti] << " | "
                  << jc << " | " << mcs[ti] << " | " << mc << " | " << crossM << " | "
                  << cross1508 << " |\n";
    }

    // ---- MC with multiple seeds ----
    struct Variant {
        std::string name;
        int kind;  // 0=ic, 1=clamp, 2=mix
        const std::vector<double>* I;
        double eta;
        double setupUs;
    };
    std::vector<Variant> vars = {
        {"ImplicitCapture", 0, nullptr, 0.0, 0.0},
        {"DirBias-yavg", 1, &I0, 0.0, basisUs},
        {"DirBias-MG-naive", 1, &mgF, 0.0, setupMG + mc4 * mgCycleUs},
        {"DirBias-MG-floor0.1%", 1, &Ffloor, 0.0, setupMG + mc4 * mgCycleUs},
        {"DirBias-MG-damped", 1, &Fdamp, 0.0, setupMG + mc4 * mgCycleUs},
        {"DirBias-MG-cpos", 1, &Fcpos, 0.0, setupMG + cpos * mgCycleUs},
        {"DirBias-MG-mix eta=0.001", 2, &mgF, 0.001, setupMG + mc4 * mgCycleUs},
        {"DirBias-MG-mix eta=0.01", 2, &mgF, 0.01, setupMG + mc4 * mgCycleUs},
        {"DirBias-MG-mix eta=0.05", 2, &mgF, 0.05, setupMG + mc4 * mgCycleUs},
        {"DirBias-Jacobi(1e-4)", 1, &jacF, 0.0, jm4 * jacStepUs},
        {"DirBias-exact", 1, &T, 0.0, denseUs},
        {"DirBias-exact-mix eta=0.001", 2, &T, 0.001, denseUs},
        {"DirBias-exact-mix eta=0.01", 2, &T, 0.01, denseUs},
        {"DirBias-exact-mix eta=0.05", 2, &T, 0.05, denseUs},
        {"DirBias-Jacobi-mix eta=0.001", 2, &jacF, 0.001, jm4 * jacStepUs},
    };

    struct Row {
        std::string name;
        double mean, se, z, usroot, fom;
        double zmin, zmax;
        double collroot;
        double q50, q90, q99, q999, qmax, topshare;
        double setupUs, t1e2, t1e3, t1e4, hn4;
        bool ok;
        bool zerovar;
    };
    std::vector<Row> rows;

    std::cout << "\n=== MC validation 32x32, S=" << S << " seeds x H=" << H
              << " (pooled " << (S * H) << ") ===\n";
    for (const Variant& v : vars) {
        double sumAll = 0.0, sqAll = 0.0;
        long long collAll = 0;
        double secAll = 0.0;
        std::vector<double> wAll;
        wAll.reserve(static_cast<size_t>(S * H));
        std::vector<double> zSeeds;
        for (int si = 0; si < S; ++si) {
            std::uint64_t seed = baseSeed + 101ULL * (si + 1);
            std::mt19937_64 rng(seed);
            long long coll = 0;
            double sum = 0.0, sq = 0.0;
            auto t0 = std::chrono::steady_clock::now();
            for (long long h = 0; h < H; ++h) {
                Sample sp;
                if (v.kind == 0) sp = icSample(rng, m, sx, sy, coll);
                else if (v.kind == 1) sp = dirClampSample(rng, m, sx, sy, *v.I, coll);
                else sp = dirMixSample(rng, m, sx, sy, *v.I, v.eta, coll);
                sum += sp.score; sq += sp.score * sp.score;
                wAll.push_back(sp.w);
            }
            auto t1 = std::chrono::steady_clock::now();
            secAll += std::chrono::duration<double>(t1 - t0).count();
            double mean = sum / H;
            double varS = (sq - sum * sum / H) / (H - 1);
            if (varS < 0.0) varS = 0.0;
            double seS = std::sqrt(varS / H);
            double zS = 0.0;
            if (seS > 0.0) zS = (mean - tRef) / seS;
            else zS = (std::fabs(mean - tRef) <= 1e-9 * std::max(1.0, std::fabs(tRef))) ? 0.0
                                                                                       : std::numeric_limits<double>::infinity();
            zSeeds.push_back(zS);
            sumAll += sum; sqAll += sq; collAll += coll;
        }
        long long n = static_cast<long long>(S) * H;
        double mean = sumAll / n;
        double varS = (sqAll - sumAll * sumAll / n) / (n - 1);
        if (varS < 0.0) varS = 0.0;
        bool zerovar = (varS <= 1e-30 * mean * mean);
        double se = zerovar ? 0.0 : std::sqrt(varS / n);
        double z = 0.0;
        if (!zerovar) z = (mean - tRef) / se;
        else z = (std::fabs(mean - tRef) <= 1e-9 * std::max(1.0, std::fabs(tRef))) ? 0.0
                                                                                   : std::numeric_limits<double>::infinity();
        double usroot = secAll * 1e6 / n;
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
        double sumW = 0.0;
        for (double wv : wAll) sumW += wv;
        size_t topn = std::max<size_t>(1, wAll.size() / 1000);
        double topSum = 0.0;
        for (size_t i = ws.size() - topn; i < ws.size(); ++i) topSum += ws[i];
        double topshare = (sumW > 0.0) ? topSum / sumW : 0.0;

        bool ok = true;
        if (z == std::numeric_limits<double>::infinity()) ok = false;
        else if (std::fabs(z) > 3.0) ok = false;
        if (!ok) addFail(v.name);

        double relvar = (varS > 0.0) ? varS / (mean * mean) : 0.0;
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

        rows.push_back({v.name, mean, se, z, usroot, fom, zmin, zmax,
                        static_cast<double>(collAll) / n, q50, q90, q99, q999, qmax,
                        topshare, v.setupUs, t1e2, t1e3, t1e4, h1e4, ok, zerovar});

        std::cout << "done: " << v.name << " (z=" << std::fixed << std::setprecision(3) << z
                  << ", us/root=" << std::setprecision(3) << usroot << ")\n";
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
    std::cout << "\nnote: mixture sampling q=(1-eta)*qg+eta*q0 (q0=1/4) uses actual mixture q in\n";
    std::cout << "      weight denominator w *= 0.25/q -> unbiased (B) whenever q>0 on the support.\n";
    std::cout << "      qg normalized from positive part of MG(1e-4) field; falls back to q0 if Zg=0.\n";
    std::cout << "      q>=eta*q0=eta/4 guarantees local support; long-path finite variance is not\n";
    std::cout << "      guaranteed theoretically and is checked empirically via weight quantiles/max.\n";
    std::cout << "      setupUs includes MG setup + cycles (or Jacobi steps / yavg basis / dense solve).\n";
    return 0;
}
