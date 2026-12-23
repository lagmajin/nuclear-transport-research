#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <iomanip>
#include <string>
#include <chrono>
#include <cstdint>
#include <limits>
#include <array>
#include <utility>
#include <algorithm>

static const int GX = 8;
static const int GY = 8;

struct Params {
    // source region: x=srcX, y in [srcYlo, srcYhi]
    int srcX = 1;
    int srcYlo = 3, srcYhi = 6;
    long long histories = 50000;
    double cLow = 0.5;
    double cUp = 2.0;
    std::uint64_t baseSeed = 20261223ULL;
};

struct Counters {
    long long collisions = 0;
    long long rrKill = 0, rrSurvive = 0, splitEvents = 0, daughters = 0, overflow = 0;
};

struct Result {
    std::string name;
    double mean, se, bias, z;
    double collPerRoot, usPerRoot, fom;
    long long rrKill, rrSurvive, splitEvents;
    double daugPerRoot;
    long long overflow;
    std::uint64_t seed;
};

static int IDX(int x, int y) { return (y - 1) * GX + (x - 1); }
static int NNODES() { return GX * GY; }

static double aGrid(int x, int y) {
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double sGrid(int x, int y) { return 1.0 - aGrid(x, y); }

static std::vector<double> solve2D() {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double si = sGrid(x, y);
            A[i][i] = 1.0;
            if (x == 1) { /* left boundary score 0 */ }
            else A[i][IDX(x - 1, y)] -= si / 4.0;
            if (x == GX) b[i] += si / 4.0;
            else A[i][IDX(x + 1, y)] -= si / 4.0;
            if (y == 1) { /* bottom score 0 */ }
            else A[i][IDX(x, y - 1)] -= si / 4.0;
            if (y == GY) { /* top score 0 */ }
            else A[i][IDX(x, y + 1)] -= si / 4.0;
        }
    }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < N; ++r) {
            if (std::fabs(A[r][col]) > best) { best = std::fabs(A[r][col]); piv = r; }
        }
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

static std::vector<std::pair<int,int>> sourceNodes(const Params& p) {
    std::vector<std::pair<int,int>> v;
    for (int y = p.srcYlo; y <= p.srcYhi; ++y) v.push_back({p.srcX, y});
    return v;
}

static double analogTrial2D(std::mt19937_64& rng, const Params& p,
                            const std::vector<double>& T, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    auto nodes = sourceNodes(p);
    int idx = static_cast<int>(U(rng) * nodes.size());
    if (idx >= (int)nodes.size()) idx = (int)nodes.size() - 1;
    int x = nodes[idx].first, y = nodes[idx].second;
    while (true) {
        ++coll;
        double a = aGrid(x, y);
        if (U(rng) < a) return 0.0;
        int dir = static_cast<int>(U(rng) * 4.0);
        if (dir > 3) dir = 3;
        int nx = x, ny = y;
        if (dir == 0) nx = x - 1;
        else if (dir == 1) nx = x + 1;
        else if (dir == 2) ny = y - 1;
        else ny = y + 1;
        if (nx == 0) return 0.0;
        if (nx == GX + 1) return 1.0;
        if (ny == 0 || ny == GY + 1) return 0.0;
        x = nx; y = ny;
    }
}

// unified non-analog trial (implicit capture). flags: useSourceBias, useDirBias, useWindow
static double nonAnalogTrial2D(std::mt19937_64& rng, const Params& p,
                              const std::vector<double>& I, double K,
                              double cLow, double cUp,
                              bool useSourceBias, bool useDirBias, bool useWindow,
                              const std::vector<double>& T,
                              Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    auto nodes = sourceNodes(p);
    int nsrc = (int)nodes.size();

    // sample source
    int x, y;
    double w;
    if (useSourceBias) {
        // biased source q_i = I[node]/sumI over source region
        double sumI = 0.0;
        for (auto& nd : nodes) sumI += I[IDX(nd.first, nd.second)];
        double u = U(rng);
        double cum = 0.0;
        int chosen = nsrc - 1;
        for (int k = 0; k < nsrc; ++k) {
            cum += I[IDX(nodes[k].first, nodes[k].second)] / sumI;
            if (u < cum) { chosen = k; break; }
        }
        x = nodes[chosen].first; y = nodes[chosen].second;
        double P = 1.0 / nsrc;
        double q = I[IDX(x, y)] / sumI;
        w = P / q;
    } else {
        int idx = static_cast<int>(U(rng) * nsrc);
        if (idx >= nsrc) idx = nsrc - 1;
        x = nodes[idx].first; y = nodes[idx].second;
        w = 1.0;
    }

    if (!useWindow) {
        while (true) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            int dir;
            if (useDirBias) {
                double imp[4];
                if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
                if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
                if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
                if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
                double sumI = imp[0] + imp[1] + imp[2] + imp[3];
                if (sumI <= 0.0) {
                    dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                } else {
                    double r = U(rng) * sumI;
                    double cum = 0.0;
                    dir = 3;
                    for (int d = 0; d < 4; ++d) {
                        cum += imp[d];
                        if (r < cum) { dir = d; break; }
                    }
                    double qd = (sumI > 0.0) ? (imp[dir] / sumI) : 0.25;
                    if (qd < 1e-12) qd = 1e-12;
                    w *= (0.25 / qd);
                }
            } else {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
            }
            int nx = x, ny = y;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else ny = y + 1;
            if (nx == 0) return 0.0;
            if (nx == GX + 1) return w;
            if (ny == 0 || ny == GY + 1) return 0.0;
            x = nx; y = ny;
        }
    }

    // windowed (stack-based)
    constexpr int CAP = 1024;
    std::array<std::tuple<int, int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int xx, int yy, double ww) {
        if (top < CAP) stk[top++] = {xx, yy, ww};
        else ++cnt.overflow;
    };
    push(x, y, w);
    double score = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [cx, cy, cw] = stk[--top];
        x = cx; y = cy; w = cw;
        bool alive = true;
        while (alive) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            int dir;
            if (useDirBias) {
                double imp[4];
                if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
                if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
                if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
                if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
                double sumI = imp[0] + imp[1] + imp[2] + imp[3];
                if (sumI <= 0.0) {
                    dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                } else {
                    double r = U(rng) * sumI;
                    double cum = 0.0;
                    dir = 3;
                    for (int d = 0; d < 4; ++d) {
                        cum += imp[d];
                        if (r < cum) { dir = d; break; }
                    }
                    double qd = (sumI > 0.0) ? (imp[dir] / sumI) : 0.25;
                    if (qd < 1e-12) qd = 1e-12;
                    w *= (0.25 / qd);
                }
            } else {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
            }
            int nx = x, ny = y;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else ny = y + 1;
            if (nx == 0) { alive = false; break; }
            if (nx == GX + 1) { score += w; alive = false; break; }
            if (ny == 0 || ny == GY + 1) { alive = false; break; }
            x = nx; y = ny;
            double m = w * I[IDX(x, y)];
            if (m < mL) {
                double pSurvive = m / mS;
                if (U(rng) < pSurvive) {
                    w = mS / I[IDX(x, y)];
                    ++cnt.rrSurvive;
                } else {
                    ++cnt.rrKill;
                    alive = false;
                    break;
                }
            } else if (m > mU) {
                int n = static_cast<int>(std::ceil(m / mU));
                if (n < 2) n = 2;
                double wd = w / n;
                for (int k = 0; k < n; ++k) {
                    if (top < CAP) stk[top++] = {x, y, wd};
                    else ++cnt.overflow;
                }
                ++cnt.splitEvents;
                cnt.daughters += n;
                alive = false;
                break;
            }
        }
    }
    return score;
}

static double nonAnalogTrial2D(std::mt19937_64& rng, const Params& p,
                              const std::vector<double>& I, double K,
                              double cLow, double cUp,
                              bool useSourceBias, bool useDirBias, bool useWindow,
                              Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    auto nodes = sourceNodes(p);
    int nsrc = (int)nodes.size();
    int x, y;
    double w;
    if (useSourceBias) {
        double sumI = 0.0;
        for (auto& nd : nodes) sumI += I[IDX(nd.first, nd.second)];
        double u = U(rng);
        double cum = 0.0;
        int chosen = nsrc - 1;
        for (int k = 0; k < nsrc; ++k) {
            cum += I[IDX(nodes[k].first, nodes[k].second)] / sumI;
            if (u < cum) { chosen = k; break; }
        }
        x = nodes[chosen].first; y = nodes[chosen].second;
        double P = 1.0 / nsrc;
        double q = I[IDX(x, y)] / sumI;
        w = P / q;
    } else {
        int idx = static_cast<int>(U(rng) * nsrc);
        if (idx >= nsrc) idx = nsrc - 1;
        x = nodes[idx].first; y = nodes[idx].second;
        w = 1.0;
    }

    if (!useWindow) {
        while (true) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            int dir;
            if (useDirBias) {
                double imp[4];
                if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
                if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
                if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
                if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
                double sumI = imp[0] + imp[1] + imp[2] + imp[3];
                if (sumI <= 0.0) {
                    dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                } else {
                    double r = U(rng) * sumI;
                    double cum = 0.0;
                    dir = 3;
                    for (int d = 0; d < 4; ++d) {
                        cum += imp[d];
                        if (r < cum) { dir = d; break; }
                    }
                    double qd = (sumI > 0.0) ? (imp[dir] / sumI) : 0.25;
                    if (qd < 1e-12) qd = 1e-12;
                    w *= (0.25 / qd);
                }
            } else {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
            }
            int nx = x, ny = y;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else ny = y + 1;
            if (nx == 0) return 0.0;
            if (nx == GX + 1) return w;
            if (ny == 0 || ny == GY + 1) return 0.0;
            x = nx; y = ny;
        }
    }

    constexpr int CAP = 1024;
    std::array<std::tuple<int, int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int xx, int yy, double ww) {
        if (top < CAP) stk[top++] = {xx, yy, ww};
        else ++cnt.overflow;
    };
    push(x, y, w);
    double score = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [cx, cy, cw] = stk[--top];
        x = cx; y = cy; w = cw;
        bool alive = true;
        while (alive) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            int dir;
            if (useDirBias) {
                double imp[4];
                if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
                if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
                if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
                if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
                double sumI = imp[0] + imp[1] + imp[2] + imp[3];
                if (sumI <= 0.0) {
                    dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                } else {
                    double r = U(rng) * sumI;
                    double cum = 0.0;
                    dir = 3;
                    for (int d = 0; d < 4; ++d) {
                        cum += imp[d];
                        if (r < cum) { dir = d; break; }
                    }
                    double qd = (sumI > 0.0) ? (imp[dir] / sumI) : 0.25;
                    if (qd < 1e-12) qd = 1e-12;
                    w *= (0.25 / qd);
                }
            } else {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
            }
            int nx = x, ny = y;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else ny = y + 1;
            if (nx == 0) { alive = false; break; }
            if (nx == GX + 1) { score += w; alive = false; break; }
            if (ny == 0 || ny == GY + 1) { alive = false; break; }
            x = nx; y = ny;
            double m = w * I[IDX(x, y)];
            if (m < mL) {
                double pSurvive = m / mS;
                if (U(rng) < pSurvive) {
                    w = mS / I[IDX(x, y)];
                    ++cnt.rrSurvive;
                } else {
                    ++cnt.rrKill;
                    alive = false;
                    break;
                }
            } else if (m > mU) {
                int n = static_cast<int>(std::ceil(m / mU));
                if (n < 2) n = 2;
                double wd = w / n;
                for (int k = 0; k < n; ++k) {
                    if (top < CAP) stk[top++] = {x, y, wd};
                    else ++cnt.overflow;
                }
                ++cnt.splitEvents;
                cnt.daughters += n;
                alive = false;
                break;
            }
        }
    }
    return score;
}

int main() {
    Params p;
    std::vector<double> T = solve2D();
    const int nsrc = p.srcYhi - p.srcYlo + 1;
    double tSrc = 0.0;
    for (int y = p.srcYlo; y <= p.srcYhi; ++y) tSrc += T[IDX(p.srcX, y)];
    tSrc /= nsrc;
    const double K = tSrc; // source particles start at m=K (biased source w0*I_src = T_src)

    std::cout << "Exp009: 2D source biasing + adjoint direction biasing (distributed source)\n";
    std::cout << "GX=" << GX << " GY=" << GY << " source region=(" << p.srcX << ","
              << p.srcYlo << ".." << p.srcYhi << ") H=" << p.histories
              << " cLow=" << p.cLow << " cUp=" << p.cUp << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption: top/bottom rows (y<=2 or y>=7): 0.20, middle rows: 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_src (avg T over source region) = " << tSrc << "  K=T_src=" << K << "\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"SourceBias", 2, p.baseSeed + 3},
        {"DirBias", 3, p.baseSeed + 4},
        {"SourceBias+DirBias", 4, p.baseSeed + 5},
        {"SourceBias+DirBias+WW", 5, p.baseSeed + 6},
    };

    std::vector<Result> results;
    std::cout << "| method | mean | SE | z | coll/root | rrKill | rrSurv | splitEv | daug/root | us/root | FOM |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";

    for (const Def& d : defs) {
        std::mt19937_64 rng(d.seed);
        Counters cnt;
        double sum = 0.0, sumSq = 0.0;

        auto t0 = std::chrono::steady_clock::now();
        for (long long h = 0; h < p.histories; ++h) {
            double sc = 0.0;
            if (d.kind == 0) {
                // analog: uniform source, absorption, isotropic
                auto nodes = sourceNodes(p);
                int idx = static_cast<int>(std::uniform_real_distribution<double>(0.0, 1.0)(rng) * nodes.size());
                if (idx >= (int)nodes.size()) idx = (int)nodes.size() - 1;
                int x = nodes[idx].first, y = nodes[idx].second;
                std::uniform_real_distribution<double> U(0.0, 1.0);
                while (true) {
                    ++cnt.collisions;
                    double a = aGrid(x, y);
                    if (U(rng) < a) { sc = 0.0; break; }
                    int dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                    int nx = x, ny = y;
                    if (dir == 0) nx = x - 1;
                    else if (dir == 1) nx = x + 1;
                    else if (dir == 2) ny = y - 1;
                    else ny = y + 1;
                    if (nx == 0) { sc = 0.0; break; }
                    if (nx == GX + 1) { sc = 1.0; break; }
                    if (ny == 0 || ny == GY + 1) { sc = 0.0; break; }
                    x = nx; y = ny;
                }
            } else if (d.kind == 1) {
                auto nodes = sourceNodes(p);
                int idx = static_cast<int>(std::uniform_real_distribution<double>(0.0, 1.0)(rng) * nodes.size());
                if (idx >= (int)nodes.size()) idx = (int)nodes.size() - 1;
                int x = nodes[idx].first, y = nodes[idx].second;
                double w = 1.0;
                std::uniform_real_distribution<double> U(0.0, 1.0);
                while (true) {
                    ++cnt.collisions;
                    w *= sGrid(x, y);
                    int dir = static_cast<int>(U(rng) * 4.0);
                    if (dir > 3) dir = 3;
                    int nx = x, ny = y;
                    if (dir == 0) nx = x - 1;
                    else if (dir == 1) nx = x + 1;
                    else if (dir == 2) ny = y - 1;
                    else ny = y + 1;
                    if (nx == 0) { sc = 0.0; break; }
                    if (nx == GX + 1) { sc = w; break; }
                    if (ny == 0 || ny == GY + 1) { sc = 0.0; break; }
                    x = nx; y = ny;
                }
            } else if (d.kind == 2) {
                sc = nonAnalogTrial2D(rng, p, T, K, p.cLow, p.cUp,
                                     true, false, false, T, cnt);
            } else if (d.kind == 3) {
                sc = nonAnalogTrial2D(rng, p, T, K, p.cLow, p.cUp,
                                     false, true, false, T, cnt);
            } else if (d.kind == 4) {
                sc = nonAnalogTrial2D(rng, p, T, K, p.cLow, p.cUp,
                                     true, true, false, T, cnt);
            } else {
                sc = nonAnalogTrial2D(rng, p, T, K, p.cLow, p.cUp,
                                     true, true, true, T, cnt);
            }
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tSrc;
        double z = (se > 0.0) ? bias / se : std::numeric_limits<double>::infinity();
        double collPerRoot = static_cast<double>(cnt.collisions) / p.histories;
        double usPerRoot = (sec * 1e6) / p.histories;
        double fom = (mean > 0.0 && se > 0.0 && sec > 0.0)
                         ? (mean * mean) / (se * se * sec) : 0.0;
        double daugPerRoot = static_cast<double>(cnt.daughters) / p.histories;

        results.push_back({d.name, mean, se, bias, z, collPerRoot, usPerRoot, fom,
                           cnt.rrKill, cnt.rrSurvive, cnt.splitEvents, daugPerRoot,
                           cnt.overflow, d.seed});

        std::cout << "| " << d.name << " | " << mean << " | " << se << " | " << z
                  << " | " << collPerRoot << " | " << cnt.rrKill << " | " << cnt.rrSurvive
                  << " | " << cnt.splitEvents << " | " << daugPerRoot << " | "
                  << usPerRoot << " | " << fom << " |\n";
    }

    std::cout << "\nchecks (finite-sample CLT, |z|<=3 OK):\n";
    for (const Result& r : results) {
        bool ok = (r.z == std::numeric_limits<double>::infinity()) || (std::fabs(r.z) <= 3.0);
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_src=" << tSrc
                  << " z=" << r.z << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
        if (r.overflow > 0)
            std::cout << "  WARNING: stack overflow count=" << r.overflow << "\n";
    }
    std::cout << "\nnote: Source region = x=1, y=" << p.srcYlo << ".." << p.srcYhi
              << " (uniform original P_i=1/" << (p.srcYhi - p.srcYlo + 1) << ").\n";
    std::cout << "      SourceBias: q_i = I_i / sumI, w0 = P_i/q_i. I=T (exact adjoint).\n";
    std::cout << "      DirBias: adjoint-driven 4-dir q=I[neighbor]/sumI (right boundary score 1).\n";
    std::cout << "      Source biasing + direction biasing + weight window are all importance sampling\n";
    std::cout << "      of the analog transition; unbiased when corrections applied (B).\n";
    std::cout << "      Reference T_src = average of T_i over source region = " << tSrc << "\n";
    std::cout << "      K=T_src so biased-source particles start at m=w0*I_src = T_src = K (in-band).\n";
    return 0;
}
