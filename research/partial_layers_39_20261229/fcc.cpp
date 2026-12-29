// An integer test for arbitrary unions of affine pieces with at least 2^19 labels.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;

using List = vector<int>;
using Coeff = int16_t;
using Space = array<int, 3>;
constexpr int B = 22, N = 1 << B, S = 8192;
List forbidden[S];
int tag[5][128], cost[5][128];
void require(bool ok, const char *msg) {
    if (!ok)
        throw runtime_error(msg);
}

// Coordinates on the 35 bits are a 13-bit syndrome and an independent 22-bit word.
// Keep only costs strictly below the target, with squared norms multiplied by four.
void enumerate(int i, int left, int s, int word) {
    if (i == 5) {
        forbidden[s].push_back(word);
        return;
    }
    for (int j = 0; j < 128; j++)
        if (cost[i][j] < left) {
            int x = word;
            if (i >= 2)
                x |= (j & 63) << ((i - 2) * 6);
            if (i >= 1)
                x |= (j >> 6) << (i + 17);
            enumerate(i + 1, left - cost[i][j], s ^ tag[i][j], x);
        }
}
void read_data() {
    int n;
    cin >> n;
    for (auto &row : tag)
        for (int &x : row) {
            cin >> x;
            require(x >= 0 && x < S, "syndrome");
        }
    for (int t = 0; t < n; t++) {
        int limit;
        cin >> limit;
        for (auto &row : cost)
            for (int &x : row) {
                cin >> x;
                require(x >= 0 && x <= 24, "cost");
            }
        require(bool(cin), "input");
        enumerate(0, limit, 0, 0);
    }
    require(forbidden[0] == List{0}, "only the origin before deduplication");
    long long total = 0;
    int possible = 0;
    for (auto &f : forbidden) {
        sort(f.begin(), f.end());
        f.erase(unique(f.begin(), f.end()), f.end());
        require(!f.empty() && f.size() < 4000, "size bound for Walsh coefficients");
        total += f.size();
        possible += f.front() != 0;
    }
    require(forbidden[0] == List{0}, "reference packing");
    cout << "Forbidden differences including zero " << total
         << ", syndromes allowing a collision " << possible << endl;
}

// Compute all character sums. Each intermediate magnitude is bounded by the
// size of the original set because the two inputs sum over disjoint supports.
void walsh(Coeff *x, int z = N) {
    if (z > 65536) {
        int h = z / 2;
        walsh(x, h);
        walsh(x + h, h);
        for (int i = 0; i < h; i++) {
            int a = x[i], b = x[i + h];
            x[i] = a + b;
            x[i + h] = a - b;
        }
        return;
    }
    for (int j = 1; j < z; j *= 2)
        for (int i = 0; i < z; i += 2 * j) {
            auto a = x + i, b = a + j;
#pragma omp simd
            for (int k = 0; k < j; k++) {
                int t = a[k];
                a[k] = t + b[k];
                b[k] = t - b[k];
            }
        }
}
int dot(int x, int y) { return __builtin_parity(x & y); }
Space canonical(int u, int v, int w) {
    int x[7] = {u, v, w, u ^ v, u ^ w, v ^ w, u ^ v ^ w};
    sort(x, x + 7);
    require(x[0] > 0, "dependent basis");
    return {x[0], x[1], x[3]};
}

// Solve w.x = 1 on every residual forbidden word. All solutions are needed.
void complete(const List &f, int u, int v, vector<Space> &candidates, int possible) {
    int pivot[B] = {}, rhs[B] = {};
    for (int x : f)
        if (!dot(u, x) && !dot(v, x)) {
            int right = 1;
            while (x) {
                int i = __builtin_ctz(x);
                if (!pivot[i]) {
                    pivot[i] = x;
                    rhs[i] = right;
                    break;
                }
                x ^= pivot[i];
                right ^= rhs[i];
            }
            if (!x && right)
                return;
        }
    List solutions{0};
    for (int j = B - 1; j >= 0; j--) {
        if (!pivot[j]) {
            int m = solutions.size();
            for (int k = 0; k < m; k++)
                solutions.push_back(solutions[k] | (1 << j));
        } else
            for (int &w : solutions)
                if (dot(pivot[j], w) != rhs[j])
                    w |= 1 << j;
    }
    for (int w : solutions)
        if (w && w < (w ^ u) && w < (w ^ v) && w < (w ^ u ^ v)) {
            if (possible) {
                int a = u >> 18, b = v >> 18, c = w >> 18;
                if (!c || a == c || b == c || (a ^ b) == c)
                    continue;
                bool ok = false;
                for (int i = possible; i; i &= i - 1)
                    if (!dot(c, __builtin_ctz(i)))
                        ok = true;
                if (!ok)
                    continue;
            }
            candidates.push_back(canonical(u, v, w));
        }
}

// In the single-layer test every nonzero row must act nontrivially on
// the last four bits. Its three-row space kills one of five weight-four patterns.
int options[16][16];
struct Trial {
    int s, anchor;
    Space space;
};
vector<Trial> find_spaces(const vector<array<int, 2>> &cases, bool single) {
    for (int i = 1; i < 16; i++)
        for (int j = 1; j < 16; j++)
            if (i != j)
                for (int m : {7, 11, 13, 14, 15})
                    if (!dot(i, m) && !dot(j, m))
                        options[i][j] |= 1 << m;
    const int low = single ? (1 << 18) : 1;
    vector<Trial> trials;

#pragma omp parallel
    {
        vector<Coeff> p(N);
        vector<List> by(4000);
        vector<Space> local;
#pragma omp for schedule(dynamic)
        for (int pos = 0; pos < int(cases.size()); pos++) {
            const auto [s, anchor] = cases[pos];
            List f = forbidden[s];
            for (int &x : f)
                x ^= anchor;
            if (find(f.begin(), f.end(), 0) != f.end())
                continue;
            local.clear();
            const int n = f.size();
            fill(p.begin(), p.end(), 0);
            for (int x : f)
                p[x] = 1;
            walsh(p.data());
            require(p[0] == n, "Walsh constant");
            int peak = -*min_element(p.begin() + low, p.end());
            require(peak < n, "unexpected one-dimensional exclusion");
            if (7 * peak < n)
                continue;
            // The seven nonconstant coefficients must sum to -n. Pick the most
            // negative one, p[u] = -i, then the least pair p[v]+p[u+v] with
            // p[v] = -j <= p[u+v]. Hence 7i >= n and 6j >= n-i.
            int lower = (n - peak + 5) / 6;
            for (int j = lower; j <= peak; j++)
                by[j].clear();
            for (int x = low; x < N; x++)
                if (p[x] <= -lower)
                    by[-p[x]].push_back(x);
            for (int i = peak; i * 7 >= n; i--)
                for (int u : by[i]) {
                    int threshold = (n - i + 2) / 3;
                    for (int j = i; 2 * j >= threshold; j--)
                        for (int v : by[j]) {
                            int y = p[u ^ v];
                            if (y < -j || y > j - threshold)
                                continue;
                            int possible = single ? options[u >> 18][v >> 18] : 0;
                            if (!single || possible)
                                complete(f, u, v, local, possible);
                        }
                }
            sort(local.begin(), local.end());
            local.erase(unique(local.begin(), local.end()), local.end());
#pragma omp critical
            {
                for (auto U : local)
                    trials.push_back({s, anchor, U});
            }
        }
    }
    return trials;
}

int neighbors(const Trial &t) {
    const auto [u, v, w] = t.space;
    int z = 8 * t.s + dot(t.anchor, u) + 2 * dot(t.anchor, v) + 4 * dot(t.anchor, w);
    List allowed = {1, 2, 3, 4, 5, 6, 7};
    for (int s = 1; s < S; s++) {
        int occupied = 0;
        for (int x : forbidden[s]) {
            int y = dot(x, u) + 2 * dot(x, v) + 4 * dot(x, w);
            occupied |= 1 << y;
            if (occupied == 255)
                break;
        }
        for (int j = 0; j < 8; j++)
            if (!(occupied >> j & 1))
                allowed.push_back(8 * s + j);
    }
    require(binary_search(allowed.begin(), allowed.end(), z), "spurious quotient");
    int count = 0;
    for (int a : allowed)
        count += binary_search(allowed.begin(), allowed.end(), a ^ z);
    return count;
}

#include "refine.hpp"

int main() {
    read_data();
    int n = 0;
    cin >> n;
    require(bool(cin) && (n == 0 || n == 16), "mode");
    vector<array<int, 2>> cases;
    if (!n) {
        for (int s = 1; s < S; s++)
            cases.push_back({s, 0});
    }
    for (int j = 0; j < n; j++) {
        int s, t;
        cin >> s >> t;
        require(cin && s > 0 && s < S && t >= 0 && t < N, "representative");
        cases.push_back({s, t});
    }
    auto trials = find_spaces(cases, n != 0);
    vector<Space> unique_spaces;
    for (auto &t : trials)
        unique_spaces.push_back(t.space);
    sort(unique_spaces.begin(), unique_spaces.end());
    unique_spaces.erase(unique(unique_spaces.begin(), unique_spaces.end()),
                        unique_spaces.end());
    cout << "Distinct spaces " << unique_spaces.size() << ", collisions " << trials.size()
         << endl;
    int high = 0;
#pragma omp parallel for reduction(max : high) schedule(dynamic, 32)
    for (int i = 0; i < int(trials.size()); i++)
        high = max(high, neighbors(trials[i]));
    cout << "Maximum number of compatible third cells " << high << endl;
    require(high == 0, "a surviving third cell");
    if (!n)
        require(unique_spaces.size() == 48487 && trials.size() == 52203, "replay count");
    else
        require(unique_spaces.size() == 888101 && trials.size() == 888237,
                "single replay count");
    if (!n)
        refinement::check(unique_spaces);
}
