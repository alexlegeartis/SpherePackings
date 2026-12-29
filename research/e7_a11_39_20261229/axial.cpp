// For each possible projected class, exhibit a representative from the
// shortest dual shell or a difference of two members of that shell.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <omp.h>
#include <set>
#include <vector>
using namespace std;
const int n = 40, N = 30240, M = 6561;
template <class T> void get(T &x) {
    if (fread(&x, sizeof x, 1, stdin) != 1)
        abort();
}
using Row = array<int, n>;
struct Point {
    Row x, y;
    int c;
};
struct Plane {
    Row x[2], y[2];
};
static_assert(sizeof(int) == 4 && sizeof(Point) == 81 * 4 && sizeof(Plane) == 160 * 4);
Point Z[N];
int reduced_inv[8][8];
alignas(64) uint16_t difference[M][M];
int coeff[M][8];
static inline int ip(const Row &a, const Row &b) {
    int s = 0;
    for (int j = 0; j < n; j++)
        s += a[j] * b[j];
    return s;
}
struct Trial {
    int head[441][M], next[N], a[N], b[N];
    int test(const Plane &p) {
        int k = ip(p.x[0], p.y[1]), D = 100 - k * k;
        if (k < 0 || k > 5 || ip(p.x[0], p.y[0]) != 10 || ip(p.x[1], p.y[1]) != 10)
            abort();
        // Pairings with u and v are fixed modulo three by the label of w.
        int L[2][8] = {};
        for (int i = 0; i < 2; i++)
            for (int u = 0; u < 8; u++)
                for (int v = 0; v < 8; v++)
                    L[i][u] += reduced_inv[u][v] * p.y[i][v];
        vector<int> tags[3][3];
        for (int c = 0; c < M; c++) {
            int u = 0, v = 0;
            for (int j = 0; j < 8; j++) {
                u += L[0][j] * coeff[c][j];
                v += L[1][j] * coeff[c][j];
            }
            tags[(u % 3 + 3) % 3][(v % 3 + 3) % 3].push_back(c);
        }
        for (int i = 0; i < N; i++) {
            a[i] = ip(p.y[0], Z[i].x) + 10;
            b[i] = ip(p.y[1], Z[i].x) + 10;
            if (unsigned(a[i]) > 20 || unsigned(b[i]) > 20)
                abort();
            int &h = head[a[i] * 21 + b[i]][Z[i].c];
            next[i] = h;
            h = i + 1;
        }
        int total = 0;
        // Test D * (3 times squared projected norm) against the target.
        auto covered = [&](int x, int y, int c, int target) {
            if (!x && !y && !c)
                return true;
            if (head[(10 + x) * 21 + 10 + y][c])
                return true;
            int f = 10 * (x * x + y * y) - 2 * k * x * y;
            auto &sub = difference[c];
            for (int i = 0; i < N; i++) {
                int u = a[i] - x, v = b[i] - y;
                if (unsigned(u) > 20 || unsigned(v) > 20)
                    continue;
                int l = head[u * 21 + v][sub[Z[i].c]];
                for (; l; l = next[l - 1])
                    if ((20 - 2 * ip(Z[i].y, Z[l - 1].x)) * D - f <= target)
                        return true;
            }
            return false;
        };
        // One sign per pair. All ties are included.
        // Normal pairings modulo the columns of the 2-by-2 Gram matrix.
        // Multiplication by its adjugate allows comparison modulo D.
        using Key = array<int, 2>;
        auto residue = [&](int x, int y) -> Key {
            return {((10 * x - k * y) % D + D) % D, ((10 * y - k * x) % D + D) % D};
        };
        auto edge = [&](set<Key> &graph, int x, int y) {
            graph.insert(residue(x, y));
            graph.insert(residue(-x, -y));
        };
        set<Key> high, top;
        for (int x = 0; x <= 5; x++)
            for (int y = (x == 0 ? 0 : -5); y <= 5; y++) {
                if (abs(x - y) > 10 - k)
                    continue;
                for (int c : tags[x % 3][(y + 6) % 3]) {
                    if (!c && !x && !y)
                        continue;
                    ++total;
                    int cap = k == 0 ? 81 * D / 5 : 16 * D;
                    if (covered(x, y, c, cap))
                        continue;
                    edge(high, x, y);
                    if (covered(x, y, c, 33 * D / 2))
                        continue;
                    edge(top, x, y);
                    if (!covered(x, y, c, 18 * D - 90))
                        abort();
                    if (k >= 3 && !(c == 0 && ((x == 3 && y == 0) || (x == 0 && y == 3) ||
                                               (x == 3 && y == 3))))
                        abort();
                }
            }
        auto exclude = [](const set<Key> &graph, int size, int modulus) {
            auto joined = [&](Key a, Key b) {
                return graph.count(
                    {(a[0] - b[0] + modulus) % modulus, (a[1] - b[1] + modulus) % modulus});
            };
            if (graph.count({0, 0}))
                abort();
            // Translate the first vertex to zero.
            for (Key a : graph)
                for (Key b : graph)
                    if (joined(a, b)) {
                        if (size == 3)
                            abort();
                        for (Key c : graph)
                            if (joined(a, c) && joined(b, c))
                                abort();
                    }
        };
        if (k >= 3) {
            // Include all six special displacements, also in the event of ties.
            for (auto z : vector<Key>{{3, 0}, {0, 3}, {3, 3}})
                edge(high, z[0], z[1]);
            // Sums of two special displacements outside the special set.
            for (auto z : vector<Key>{{3, -3}, {6, 0}, {0, 6}, {6, 6}, {6, 3}, {3, 6}}) {
                if (!covered(z[0], z[1], 0, 78 * D / 5))
                    abort();
            }
        }
        exclude(high, k ? 4 : 3, D);
        if (k == 1 || k == 2)
            exclude(top, 3, D);
        for (int i = 0; i < N; i++)
            head[a[i] * 21 + b[i]][Z[i].c] = 0;

        return total;
    }
};
int main() {
    get(Z);
    get(reduced_inv);
    int sz;
    get(sz);
    if (sz != 708)
        abort();
    for (auto &z : Z)
        if (unsigned(z.c) >= M || ip(z.x, z.y) != 10)
            abort();
    vector<Plane> P(sz);
    for (auto &p : P)
        get(p);
    for (int i = 0; i < M; i++) {
        int x = i;
        for (auto &c : coeff[i])
            c = x % 3, x /= 3;
        for (int j = 0; j < M; j++)
            difference[i][j] = 3 * difference[i / 3][j / 3] + (3 + j % 3 - i % 3) % 3;
    }
    long long total = 0;
#pragma omp parallel
    {
        auto h = make_unique<Trial>();
#pragma omp for schedule(dynamic) reduction(+ : total)
        for (int i = 0; i < sz; i++)
            total += h->test(P[i]);
    }
    if (total != 28482051)
        abort();
    cout << sz << " plane tests, " << total << " nontrivial cases including ties, 0 uncovered"
         << endl;
}
