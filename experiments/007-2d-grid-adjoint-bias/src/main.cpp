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
    int srcX = 4, srcY = 4;
    long long histories = 100000;
    double cLow = 0.5;
    double cUp = 2.0;
    double qClampLo = 0.05;
    double qClampHi = 0.95;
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
    // heterogeneous: top/bottom rows high absorption, middle rows low
    if (y <= 2 || y >= 7) return 0.20;
    return 0.10;
}
static double sGrid(int x, int y) { return 1.0 - aGrid(x, y); }

// solve 2D transport adjoint T (transmission prob to right boundary) via dense Gaussian elimination
static std::vector<double> solve2D() {
    int N = NNODES();
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double> b(N, 0.0);
    for (int y = 1; y <= GY; ++y) {
        for (int x = 1; x <= GX; ++x) {
            int i = IDX(x, y);
            double si = sGrid(x, y);
            A[i][i] = 1.0;
            // left
            if (x == 1) {
                // left boundary score 0: contributes 0
            } else {
                A[i][IDX(x - 1, y)] -= si / 4.0;
            }
            // right
            if (x == GX) {
                b[i] += si / 4.0; // right boundary score 1
            } else {
                A[i][IDX(x + 1, y)] -= si / 4.0;
            }
            // down
            if (y == 1) {
                // bottom boundary score 0
            } else {
                A[i][IDX(x, y - 1)] -= si / 4.0;
            }
            // up
            if (y == GY) {
                // top boundary score 0
            } else {
                A[i][IDX(x, y + 1)] -= si / 4.0;
            }
        }
    }
    // Gaussian elimination with partial pivot
    for (int col = 0; col < N; ++col) {
        // pivot
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < N; ++r) {
            if (std::fabs(A[r][col]) > best) {
                best = std::fabs(A[r][col]);
                piv = r;
            }
        }
        if (piv != col) {
            std::swap(A[piv], A[col]);
            std::swap(b[piv], b[col]);
        }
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
        else x[i] = 0.0;
    }
    // pad to size N+? return T indexed by node idx; boundaries handled separately
    // We'll store T as vector<double> of size N for interior nodes; access via IDX.
    return x;
}

static double analogTrial2D(std::mt19937_64& rng, const Params& p,
                            const std::vector<double>& T, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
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
        if (nx == 0) return 0.0;          // left boundary: score 0
        if (nx == GX + 1) return 1.0;     // right boundary: score 1
        if (ny == 0 || ny == GY + 1) return 0.0; // top/bottom: score 0
        x = nx; y = ny;
    }
}

static double icTrial2D(std::mt19937_64& rng, const Params& p,
                        const std::vector<double>& T, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid(x, y);
        int dir = static_cast<int>(U(rng) * 4.0);
        if (dir > 3) dir = 3;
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

// windowed 2D trial; I is importance vector (size N), K=I[source]
static double wwTrial2D(std::mt19937_64& rng, const Params& p,
                        const std::vector<double>& I, double K,
                        double cLow, double cUp, Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr int CAP = 1024;
    // stack of (x,y,w)
    std::array<std::tuple<int, int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int xx, int yy, double ww) {
        if (top < CAP) stk[top++] = {xx, yy, ww};
        else ++cnt.overflow;
    };
    push(p.srcX, p.srcY, 1.0);
    double score = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [x, y, w] = stk[--top];
        bool alive = true;
        while (alive) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            int dir = static_cast<int>(U(rng) * 4.0);
            if (dir > 3) dir = 3;
            int nx = x, ny = y;
            if (dir == 0) nx = x - 1;
            else if (dir == 1) nx = x + 1;
            else if (dir == 2) ny = y - 1;
            else ny = y + 1;
            if (nx == 0) { alive = false; break; }          // left: score 0
            if (nx == GX + 1) { score += w; alive = false; break; } // right: score w
            if (ny == 0 || ny == GY + 1) { alive = false; break; } // top/bottom: score 0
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
                for (int k = 0; k < n; ++k) push(x, y, wd);
                ++cnt.splitEvents;
                cnt.daughters += n;
                alive = false;
                break;
            }
        }
    }
    return score;
}

// adjoint-driven 4-dir biasing: q_d = I[neighbor]/sumI (boundary score: right=1, others 0), correction (1/4)/q
static double dirBiasTrial2D(std::mt19937_64& rng, const Params& p,
                             const std::vector<double>& I, long long& coll) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int x = p.srcX, y = p.srcY;
    double w = 1.0;
    while (true) {
        ++coll;
        w *= sGrid(x, y);
        // compute neighbor importances
        double imp[4];
        // 0=left,1=right,2=down,3=up
        // left
        if (x == 1) imp[0] = 0.0;
        else imp[0] = I[IDX(x - 1, y)];
        // right
        if (x == GX) imp[1] = 1.0;
        else imp[1] = I[IDX(x + 1, y)];
        // down
        if (y == 1) imp[2] = 0.0;
        else imp[2] = I[IDX(x, y - 1)];
        // up
        if (y == GY) imp[3] = 0.0;
        else imp[3] = I[IDX(x, y + 1)];
        double sumI = imp[0] + imp[1] + imp[2] + imp[3];
        int dir;
        double q;
        if (sumI <= 0.0) {
            dir = static_cast<int>(U(rng) * 4.0);
            if (dir > 3) dir = 3;
            q = 0.25;
        } else {
            double r = U(rng) * sumI;
            double cum = 0.0;
            dir = 3;
            for (int d = 0; d < 4; ++d) {
                cum += imp[d];
                if (r < cum) { dir = d; break; }
            }
            q = imp[dir] / sumI;
            if (q < 1e-12) q = 1e-12;
        }
        double corr = (q > 0.0) ? (0.25 / q) : 1.0;
        w *= corr;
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

// DirBias + WW combined (2D)
static double dirBiasWWTrial2D(std::mt19937_64& rng, const Params& p,
                              const std::vector<double>& I, double K,
                              double cLow, double cUp, Counters& cnt) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr int CAP = 1024;
    std::array<std::tuple<int, int, double>, CAP> stk;
    int top = 0;
    auto push = [&](int xx, int yy, double ww) {
        if (top < CAP) stk[top++] = {xx, yy, ww};
        else ++cnt.overflow;
    };
    push(p.srcX, p.srcY, 1.0);
    double score = 0.0;
    const double mL = cLow * K;
    const double mU = cUp * K;
    const double mS = K;

    while (top > 0) {
        auto [x, y, w] = stk[--top];
        bool alive = true;
        while (alive) {
            ++cnt.collisions;
            w *= sGrid(x, y);
            // adjoint-driven direction sampling
            double imp[4];
            if (x == 1) imp[0] = 0.0; else imp[0] = I[IDX(x - 1, y)];
            if (x == GX) imp[1] = 1.0; else imp[1] = I[IDX(x + 1, y)];
            if (y == 1) imp[2] = 0.0; else imp[2] = I[IDX(x, y - 1)];
            if (y == GY) imp[3] = 0.0; else imp[3] = I[IDX(x, y + 1)];
            double sumI = imp[0] + imp[1] + imp[2] + imp[3];
            int dir;
            double q;
            if (sumI <= 0.0) {
                dir = static_cast<int>(U(rng) * 4.0);
                if (dir > 3) dir = 3;
                q = 0.25;
            } else {
                double r = U(rng) * sumI;
                double cum = 0.0;
                dir = 3;
                for (int d = 0; d < 4; ++d) {
                    cum += imp[d];
                    if (r < cum) { dir = d; break; }
                }
                q = imp[dir] / sumI;
                if (q < 1e-12) q = 1e-12;
            }
            double corr = (q > 0.0) ? (0.25 / q) : 1.0;
            w *= corr;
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
    const double tRef = T[IDX(p.srcX, p.srcY)];
    const double K = tRef;

    std::cout << "Exp007: 2D grid adjoint biasing (8x8, heterogeneous absorption)\n";
    std::cout << "GX=" << GX << " GY=" << GY << " src=(" << p.srcX << "," << p.srcY
              << ") H=" << p.histories << " cLow=" << p.cLow << " cUp=" << p.cUp
              << " baseSeed=" << p.baseSeed << "\n";
    std::cout << "absorption: top/bottom rows (y<=2 or y>=7): 0.20, middle rows: 0.10\n";
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "T_ref(source) = " << tRef << "  K=I[source]=" << K << "\n\n";

    struct Def { std::string name; int kind; std::uint64_t seed; };
    std::vector<Def> defs = {
        {"Analog", 0, p.baseSeed + 1},
        {"ImplicitCapture", 1, p.baseSeed + 2},
        {"WW-2D", 2, p.baseSeed + 3},
        {"DirBias-adjoint-2D", 3, p.baseSeed + 4},
        {"DirBias-adjoint+WW-2D", 4, p.baseSeed + 5},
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
            if (d.kind == 0) sc = analogTrial2D(rng, p, T, cnt.collisions);
            else if (d.kind == 1) sc = icTrial2D(rng, p, T, cnt.collisions);
            else if (d.kind == 2) sc = wwTrial2D(rng, p, T, K, p.cLow, p.cUp, cnt);
            else if (d.kind == 3) sc = dirBiasTrial2D(rng, p, T, cnt.collisions);
            else sc = dirBiasWWTrial2D(rng, p, T, K, p.cLow, p.cUp, cnt);
            sum += sc;
            sumSq += sc * sc;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        double mean = sum / p.histories;
        double var = (sumSq - sum * sum / p.histories) / (p.histories - 1);
        if (var < 0.0) var = 0.0;
        double se = std::sqrt(var / p.histories);
        double bias = mean - tRef;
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
        bool ok = std::fabs(r.z) <= 3.0;
        std::cout << "- " << r.name << ": mean=" << r.mean << " T_ref=" << tRef
                  << " z=" << r.z << " -> " << (ok ? "OK" : "CHECK FAILED") << "\n";
        if (r.overflow > 0)
            std::cout << "  WARNING: stack overflow count=" << r.overflow << "\n";
    }
    std::cout << "\nnote: 2D grid 8x8, source (4,4), detector = right boundary (x=9).\n";
    std::cout << "      Left/top/bottom boundaries score 0 (absorbing). Interior absorption heterogeneous.\n";
    std::cout << "      I=T (exact adjoint via dense 64x64 Gaussian elimination). K=I[source].\n";
    std::cout << "      DirBias uses 4-dir adjoint-driven q=I[neighbor]/sumI (boundary score: right=1, others 0).\n";
    std::cout << "      Correction (1/4)/q per chosen direction; unbiased since sum q=1 and 4*(1/4)=1.\n";
    return 0;
}
