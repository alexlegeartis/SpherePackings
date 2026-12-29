// All arithmetic for projected distances, clique bounds and witnesses is integral.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>

#include <iostream>
#include <stdexcept>

using namespace std;
constexpr int T = 2187, N = T * 10, K = 30240;
using Vec = array<int, 40>;
Vec dual[K], pairing[K];
uint16_t dif[T][T];
int caps[181];
using Word = uint64_t;
struct Graph {
    int width;
    vector<vector<Word>> adj;
    int64_t nodes = 0;
    // Greedily color into independent sets. In reverse branching order,
    // col[i] bounds the maximum clique in the remaining prefix.
    bool find(vector<Word> cand, int need) {
        ++nodes;
        if (!need)
            return true;
        vector<int> order, col;
        vector<Word> pool = cand, group;
        int clr = 0;
        for (int start = 0; start < width;) {
            if (!pool[start]) {
                ++start;
                continue;
            }
            ++clr;
            group = pool;
            for (int i = start; i < width; ++i)
                while (group[i]) {
                    int v = 64 * i + __builtin_ctzll(group[i]);
                    order.push_back(v);
                    col.push_back(clr);
                    group[i] &= group[i] - 1;
                    pool[i] &= ~(Word(1) << (v & 63));
                    const auto &row = adj[v];
                    for (int j = i; j < width; ++j)
                        group[j] &= ~row[j];
                }
        }
        for (int i = int(order.size()) - 1; i >= 0 && col[i] >= need; --i) {
            int v = order[i];
            for (int j = 0; j < width; ++j)
                group[j] = cand[j] & adj[v][j];
            if (find(group, need - 1))
                return true;
            cand[v >> 6] &= ~(Word(1) << (v & 63));
        }
        return false;
    }
    bool has(const vector<int> &D, int b, int target) {
        // Translate one vertex to 0 and restrict to its neighbors.
        vector<int> ids;
        for (int i = 1; i < N; ++i)
            if (D[i] <= b)
                ids.push_back(i);
        int n = ids.size();
        if (n < target - 1)
            return false;
        width = (n + 63) / 64;
        adj.assign(n, vector<Word>(width));
        for (int i = 0; i < n; ++i) {
            int a = ids[i], r = a % 10;
            auto &p = dif[a / 10];
            for (int j = 0; j < i; ++j) {
                int y = ids[j];
                if (D[p[y / 10] + (10 + r - y % 10) % 10] <= b) {
                    adj[i][j >> 6] |= Word(1) << (j & 63);
                    adj[j][i >> 6] |= Word(1) << (i & 63);
                }
            }
        }
        vector<Word> pool(width);
        for (int i = 0; i < n; ++i)
            pool[i >> 6] |= Word(1) << (i & 63);
        return find(pool, target - 1);
    }
};
template <class T> void read_row(T &a) {
    if (fread(&a, sizeof(a), 1, stdin) != 1)
        throw runtime_error("input");
}
struct Search {
    array<int, K> id, d;
    vector<int> witnesses() {
        // Upper bounds for 30 times the squared depth in each section phase.
        // First use single projections, then differences of two projections.
        vector<int> best(N, 200);
        vector<vector<int>> idx(N);
        for (int i = 0; i < K; ++i) {
            idx[id[i]].push_back(i);
            best[id[i]] = min(best[id[i]], 100 - d[i] * d[i]);
        }
        best[0] = 0;
        for (int t = 1; t < N; ++t) {
            if (best[t] <= 100)
                continue;
            // Stopping early at 160 can only weaken the resulting bound.
            int x = t / 10, r = t % 10;
            for (int i = 0; i < K && best[t] > 160; ++i) {
                int k = dif[id[i] / 10][x] + (10 + id[i] % 10 - r) % 10;
                for (int j : idx[k]) {
                    int z = d[i] - d[j];
                    if (abs(z) > 5)
                        continue;
                    int dot = 0;
                    for (int l = 0; l < 40; ++l)
                        dot += pairing[i][l] * dual[j][l];
                    int val = 200 - 20 * dot - z * z;
                    if (val < best[t])
                        best[t] = val;
                    if (val <= 160)
                        break;
                }
            }
            if (best[t] > 171) {
                cerr << "unresolved " << t << endl;
                throw runtime_error("missing witness");
            }
        }
        for (int t = 0; t < N; ++t) {
            int k = dif[0][t / 10] + (10 - t % 10) % 10;
            best[k] = best[t] = min(best[t], best[k]);
        }
        // Convert to deficits. Zero phase is never an allowed edge.
        for (int &a : best)
            a = 180 - a;
        return best;
    }
    int64_t run(int num) {
        auto D = witnesses();
        Graph g;
        // A witness at 160 is exact, since a shorter lift would occur
        // among the exhaustive single projections of height 100.
        auto lower = D;
        for (int &a : lower)
            if (a != 20)
                a = 180;
        if (!g.has(lower, 20, 9))
            throw runtime_error("no nine");
        for (int b = 0; b < 180; ++b) {
            if (count(D.begin(), D.end(), b) == 0 || caps[b] >= N)
                continue;
            if (g.has(D, b, caps[b] + 1)) {
                cerr << "hit " << num << " b " << b << " target " << caps[b] + 1 << endl;
                throw runtime_error("upper failed");
            }
        }
        return g.nodes;
    }
};
int main() {
    static_assert(sizeof(int) == 4 && sizeof(Vec) == 160);
    int n;
    read_row(n);
    if (n != 118)
        throw runtime_error("class count");
    read_row(caps);
    read_row(dual);
    read_row(pairing);
    // Difference in the elementary ternary group, multiplied by 10.
    for (int i = 0; i < T; ++i)
        for (int j = 0; j < T; ++j)
            dif[i][j] = 3 * dif[i / 3][j / 3] + 10 * ((i % 3 + 3 - j % 3) % 3);
    vector<Search> form(n);
    for (auto &s : form) {
        read_row(s.id);
        read_row(s.d);
    }
    int64_t total = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : total)
    for (int i = 0; i < n; ++i)
        total += form[i].run(i);
    cout << "PASS, 118 canonical motif bounds, 118 nine-cliques, " << total << " search nodes"
         << endl;
}
