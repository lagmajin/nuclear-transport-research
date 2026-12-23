// Exp103: general formula for m_pos.
//
// Claim: m_pos = 1 + ecc, where ecc is the eccentricity of the score face in
// the reverse support graph of the transport operator
//   (node u can feed node v = u + d for a direction d that stays in the domain,
//    and every node on the score face x = gx is a source),
//   ecc = max over nodes of dist(node, score face).
//
// For the layered medium this gives m_pos = gx in every dimension and shape,
// independent of the barrier strength b and the absorption scale: the support
// graph only sees the geometry (absorption keeps s > 0, barriers only change
// weights, not support).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <queue>
#include <string>
#include <vector>

struct Model {
    int gx = 32, gy = 32, gz = 1;
    int dim = 2;
    int dirs = 4;
    std::vector<int> bx{20};
    double b = 0.15;
    double aScale = 1.0;
    long long size() const { return static_cast<long long>(gx) * gy * gz; }
    double a(int x, int y) const {
        int hi = gy / 4;
        double aa = (y <= hi || y > gy - hi) ? 0.20 : 0.10;
        aa *= aScale;
        for (int p : bx)
            if (x == p) aa += b;
        return aa;
    }
    double s(int x, int y) const { return 1.0 - a(x, y); }
};

static const int DX[6] = {-1, 1, 0, 0, 0, 0};
static const int DY[6] = {0, 0, -1, 1, 0, 0};
static const int DZ[6] = {0, 0, 0, 0, -1, 1};

static inline bool inDomain(const Model& m, int x, int y, int z) {
    return x >= 1 && x <= m.gx && y >= 1 && y <= m.gy && z >= 1 && z <= m.gz;
}
static inline long long nodeIndex(const Model& m, int x, int y, int z) {
    return (static_cast<long long>(z - 1) * m.gy + (y - 1)) * m.gx + (x - 1);
}

static void jacobiStep(const Model& m, std::vector<double>& f) {
    std::vector<double> next(f.size(), 0.0);
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y)
            for (int x = 1; x <= m.gx; ++x) {
                const long long i = nodeIndex(m, x, y, z);
                double sum = 0.0;
                for (int d = 0; d < m.dirs; ++d) {
                    int nx = x + DX[d], ny = y + DY[d], nz = z + DZ[d];
                    if (inDomain(m, nx, ny, nz)) sum += f[nodeIndex(m, nx, ny, nz)];
                }
                const double si = m.s(x, y);
                next[i] = (si / m.dirs) * sum + ((x == m.gx) ? si / m.dirs : 0.0);
            }
    f.swap(next);
}

// First m with f > 0 everywhere after m Jacobi steps from zero.
static int mposEmpirical(const Model& m, int cap) {
    std::vector<double> f(m.size(), 0.0);
    for (int k = 1; k <= cap; ++k) {
        jacobiStep(m, f);
        bool all = true;
        for (double v : f)
            if (!(v > 0.0)) { all = false; break; }
        if (all) return k;
    }
    return -1;
}

// 1 + eccentricity of the score face in the reverse support graph.
static int mposSupport(const Model& m) {
    std::vector<int> dist(m.size(), -1);
    std::queue<long long> q;
    for (int z = 1; z <= m.gz; ++z)
        for (int y = 1; y <= m.gy; ++y) {
            long long i = nodeIndex(m, m.gx, y, z);
            dist[i] = 0;
            q.push(i);
        }
    while (!q.empty()) {
        long long v = q.front(); q.pop();
        int x = int(v % m.gx) + 1;
        int y = int((v / m.gx) % m.gy) + 1;
        int z = int(v / (static_cast<long long>(m.gx) * m.gy)) + 1;
        for (int d = 0; d < m.dirs; ++d) {
            int px = x - DX[d], py = y - DY[d], pz = z - DZ[d];
            if (!inDomain(m, px, py, pz)) continue;
            long long u = nodeIndex(m, px, py, pz);
            if (dist[u] < 0) { dist[u] = dist[v] + 1; q.push(u); }
        }
    }
    int ecc = 0;
    for (long long i = 0; i < m.size(); ++i) {
        if (dist[i] < 0) return -1;  // unreachable node
        ecc = std::max(ecc, dist[i]);
    }
    return ecc + 1;
}

int main() {
    struct Case { int dim, gx, gy, gz; std::vector<int> bx; double b, aScale; };
    std::vector<Case> cases;
    for (int L : {16, 64, 128}) cases.push_back({1, L, 1, 1, {L / 2}, 0.15, 1.0});
    for (int L : {8, 16, 32}) cases.push_back({2, L, L, 1, {L * 5 / 8}, 0.15, 1.0});
    cases.push_back({2, 16, 8, 1, {10}, 0.15, 1.0});
    cases.push_back({2, 8, 16, 1, {5}, 0.15, 1.0});
    cases.push_back({2, 32, 32, 1, {20}, 0.01, 1.0});
    cases.push_back({2, 32, 32, 1, {20}, 0.50, 1.0});
    cases.push_back({2, 32, 32, 1, {20}, 0.15, 0.5});
    cases.push_back({2, 32, 32, 1, {20}, 0.15, 2.0});
    cases.push_back({2, 32, 32, 1, {12, 20, 27}, 0.15, 1.0});
    cases.push_back({3, 8, 8, 8, {5}, 0.15, 1.0});
    cases.push_back({3, 12, 8, 6, {7}, 0.15, 1.0});

    std::cout << "| dim | gx | gy | gz | barriers | b | aScale | m_pos empirical | m_pos support | ecc | equal |\n";
    std::cout << "|---|---|---|---|---|---|---|---|---|---|---|\n";
    bool ok = true;
    for (auto& c : cases) {
        Model m;
        m.dim = c.dim; m.gx = c.gx; m.gy = c.gy; m.gz = c.gz;
        m.dirs = 2 * c.dim; m.bx = c.bx; m.b = c.b; m.aScale = c.aScale;
        int emp = mposEmpirical(m, m.gx + m.gy + m.gz + 5);
        int sup = mposSupport(m);
        bool eq = emp == sup && emp == m.gx;
        ok = ok && eq;
        std::string bs;
        for (size_t i = 0; i < c.bx.size(); ++i) bs += (i ? "," : "") + std::to_string(c.bx[i]);
        std::cout << "| " << c.dim << " | " << c.gx << " | " << c.gy << " | " << c.gz << " | " << bs
                  << " | " << c.b << " | " << c.aScale << " | " << emp << " | " << sup << " | "
                  << (sup - 1) << " | " << (eq ? "yes" : "NO") << " |\n";
    }
    std::cout << (ok ? "\nall cases: m_pos = 1 + ecc = gx\n" : "\nFAILED\n");
    return ok ? 0 : 1;
}
