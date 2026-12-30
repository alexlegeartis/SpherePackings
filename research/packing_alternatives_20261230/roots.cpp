// Compile after the shared minimum convolution routines in masks.cpp.
// The first pass finds every normalized mask of depth at least 6.
// The second checks the common neighbors of edges with nonzero doubles.
#include <bits/stdc++.h>
using namespace std;
int ph[128], syn[4][128];
struct Row {
    int m[4], dbl;
};
int enc(Row x) {
    int k = 0;
    for (int j = 0; j < 4; j++)
        k |= x.m[j] << (7 * j);
    return k;
}
vector<Row> R;
unordered_map<int, int> ids;
vector<Costs> C;
struct V {
    int m, p;
};
vector<vector<short>> D;
int car(int i, int j) {
    int x = 0;
    for (int l = 0; l < 4; l++)
        x ^= syn[l][ph[R[i].m[l]] & ph[R[j].m[l]]];
    return x;
}
void prep() {
    for (int i = 0; i < 128; i++) {
        cin >> ph[i];
        for (int j = 0; j < 4; j++)
            syn[j][ph[i]] = tag[j][i];
    }
    Row v;
    for (int z = 0; z < 2589; z++) {
        cin >> v.m[0] >> v.m[1] >> v.m[2] >> v.m[3] >> v.dbl;
        assert(cin);
        ids[enc(v)] = R.size();
        R.push_back(v);
    }
    int n = R.size();
    assert(n == 2589);
    C.resize(n);
#pragma omp parallel for
    for (int i = 0; i < n; i++) {
        Costs two, three;
        std::fill_n(two.h, M, 100);
        auto b = R[i].m;
        for (int j = 0; j < 128; j++)
            for (int k = 0; k < 128; k++) {
                auto &v = two.h[tag[0][j] ^ tag[1][k]];
                v = std::min<int>(v, w[b[0]][j] + w[b[1]][k]);
            }
        extend(two, three, 2, b[2]);
        extend(three, C[i], 3, b[3]);
        assert(*max_element(C[i].h, C[i].h + M) >= 24);
    }
    int count_all = 0;
    D.resize(n, vector<short>(n, -1));
    for (int i = 0; i < n; i++) {
        count_all += count_if(C[i].h, C[i].h + M, [](int a) { return a >= 24; });
        for (int j = 0; j < n; j++) {
            auto f = ids.find(enc(R[i]) ^ enc(R[j]));
            if (f != ids.end())
                D[i][j] = f->second;
        }
    }
    cout << count_all << endl;
}

void enumerate_masks() {
    append(0, 0, {});
    assert(reps.size() == 540816);
    std::vector<Costs> pairs(4 * 128);
    for (int i = 0; i < 4; i++)
        for (int l = 0; l < 128; l++) {
            auto &c = pairs[128 * i + l];
            std::fill_n(c.h, M, 100);
            for (int j = 0; j < 128; j++)
                for (int k = 0; k < 128; k++) {
                    auto &v = c.h[tag[0][j] ^ tag[1][k]];
                    v = std::min<int>(v, w[64 * (i >> 1) + (i & 1)][j] + w[l][k]);
                }
        }
#pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < int(reps.size()); i++) {
        Costs three, four;
        auto b = reps[i];
        extend(pairs[128 * ((b[0] & 1) + 2 * (b[0] >> 6)) + b[1]], three, 2, b[2]);
        extend(three, four, 3, b[3]);
        int v = *std::max_element(four.h, four.h + M);
        if (v >= 24) {
            int n = std::count(four.h, four.h + M, v);
            printf("%d %d %d %d %d %d\n", v, n, b[0], b[1], b[2], b[3]);
        }
    }
}

bool linked(V u, V v) {
    int t = D[u.m][v.m];
    if (t < 0)
        return false;
    return C[t].h[u.p ^ v.p ^ car(u.m, v.m) ^ R[v.m].dbl] >= 24;
}
struct Record {
    int mx = 0;
    vector<int> sel, sol;
    vector<V> verts;

    vector<vector<bool>> graph;
    bool dfs(const vector<int> &h, int need) {
        if (h.size() < need)
            return false;
        vector<vector<int>> bins;
        for (int i : h) {
            int k = 0;
            for (; k < bins.size(); k++) {
                bool hit = false;
                for (int j : bins[k])
                    if (graph[i][j]) {
                        hit = true;
                        break;
                    }
                if (!hit)
                    break;
            }
            if (k == bins.size())
                bins.push_back({});
            bins[k].push_back(i);
        }
        if (bins.size() < need)
            return false;
        vector<int> perm;
        for (auto &v : bins)
            perm.insert(perm.end(), v.begin(), v.end());
        for (int c = bins.size() - 1; c >= need - 1; c--) {
            for (int q : bins[c]) {
                int i = perm.back();
                perm.pop_back();
                sel.push_back(i);
                if (need == 1) {
                    sol = sel;
                    return true;
                }
                vector<int> t;
                for (int u : perm)
                    if (graph[u][i])
                        t.push_back(u);
                if (dfs(t, need - 1))
                    return true;
                sel.pop_back();
            }
        }
        return false;
    }
    void test(int i, int p) {
        verts.clear();
        for (int j = 0; j < R.size(); j++)
            if (D[i][j] >= 0) {
                int off = p ^ car(i, j) ^ R[i].dbl;
                auto &f = C[D[i][j]];
                auto &z = C[j];
                for (int a = 0; a < M; a++)
                    if (f.h[a ^ off] >= 24 && z.h[a] >= 24)
                        verts.push_back({j, a});
            }
        int n = verts.size();
        graph.assign(n, vector<bool>(n));
        for (int u = 0; u < n; u++)
            for (int v = u + 1; v < n; v++)
                if (linked(verts[u], verts[v]))
                    graph[u][v] = graph[v][u] = 1;
        vector<int> x(n);
        iota(x.begin(), x.end(), 0);
        sel.clear();
        sol.clear();
        mx = 0;
        for (int k = 7; k >= 1; k--)
            if (dfs(x, k)) {
                mx = k;
                break;
            }
    }
};
int main(int argc, char **argv) {
    for (int i = 0; i < 4; i++)
        for (auto &x : tag[i])
            cin >> x;
    for (auto &row : w)
        for (int &x : row)
            cin >> x;
    assert(cin);
#ifdef __AVX2__
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 32; j++)
            permutations[i][j] = (j ^ i) & 15;
#endif
    if (argc == 1) {
        enumerate_masks();
        return 0;
    }
    prep();
    vector<pair<int, int>> items;
    int i;
    while (cin >> i)
        if (R[i].dbl)
            for (int j = 0; j < M; j++)
                if (C[i].h[j] >= 24)
                    items.emplace_back(i, j);
    vector<int> val(items.size());
#pragma omp parallel for schedule(dynamic, 4)
    for (int k = 0; k < items.size(); k++) {
        auto [i, p] = items[k];
        Record r;
        r.test(i, p);
        assert(r.mx < 7);
        for (int a : r.sol)
            for (int b : r.sol)
                if (a != b)
                    assert(linked(r.verts[a], r.verts[b]));
        val[k] = r.mx + 2;
    }
    for (int a : val)
        cout << a << " ";
    cout << endl;
}
