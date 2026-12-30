// Vertices are (level, checksum, mask). Each edge may use its own syndrome offset.
#include <bits/stdc++.h>
using namespace std;
using Row = array<int, 12>;
const int NN = 8192;
unsigned char dist[16 * NN];
struct Test {
    int d, nb, full;
    vector<int> bs;
    array<int, 4096> sy = {}, f = {};
    vector<vector<int>> edges;

    vector<vector<bool>> graph;
    vector<int> sel, res;
    int n = 0;
    int id(int l, int i, int m) { return (l * nb + i) * 16 + m; }
    int sub(int a, int b) {
        int dl = (a / (16 * nb) - b / (16 * nb) + 12) % 12;
        return id(dl, 0, 0) + ((a ^ b) % (16 * nb));
    }
    vector<int> testcode(Row check, Row map) {
        nb = 1;
        for (int a : check)
            while (nb <= a)
                nb *= 2;
        full = 12 * nb * 16;

        for (int a = 1; a < 4096; a++) {
            sy[a] = sy[a & (a - 1)] ^ check[__builtin_ctz(a)];
            f[a] = f[a & (a - 1)] ^ map[__builtin_ctz(a)];
        }
        assert(sy[4095] == 0 && f[4095] == 0);
        edges.resize(full);
        for (int l = 0; l <= 6; l++) {
            vector<vector<pair<int, int>>> c(nb);
            for (int a = 0; a < 4096; a++) {
                int w = __builtin_popcount(a);
                if ((w + l) % 2)
                    continue;
                int v = 12 * (w + 2 * max(l - w, 0)) - l * l;
                if (v < 96)
                    c[sy[a]].emplace_back(v, f[a]);
            }
            for (int i = 0; i < nb; i++) {
                if (!l && !i)
                    continue;
                auto &ts = c[i];
                sort(ts.begin(), ts.end());
                for (int m = 0; m < 16; m++) {
                    auto &z = edges[id(l, i, m)];
                    auto D = dist + m * NN;
                    int cut = m ? 4096 : 8192;
                    for (int p = 0; p < cut; p++) {
                        bool ok = true;
                        for (auto [v, t] : ts)
                            if (D[p ^ t] * 6 + v < 96) {
                                ok = false;
                                break;
                            }
                        if (ok)
                            z.push_back(p);
                    }
                    if (m)
                        for (int j = z.size() - 1; j >= 0; j--)
                            z.push_back(z[j] + 4096);
                    if (!z.empty()) {
                        if (l > 0 && l != 6)
                            edges[id(12 - l, i, m)] = z;
                        sort(z.begin(), z.end());
                    }
                }
            }
        }
        for (int i = 0; i < full; i++)
            if (edges[i].size())
                bs.push_back(i);
        n = bs.size();
        graph.assign(n, vector<bool>(n));
        for (int j = 0; j < n; j++)
            for (int k = 0; k < j; k++)
                graph[k][j] = graph[j][k] = !edges[sub(bs[j], bs[k])].empty();
        vector<int> idx(n);
        iota(idx.begin(), idx.end(), 0);
        sort(idx.begin(), idx.end(), [&](int i, int j) {
            return count(graph[i].begin(), graph[i].end(), true) <
                   count(graph[j].begin(), graph[j].end(), true);
        });
        dfs(idx);
        return res;
    }
    void dfs(const vector<int> &h) {
        if (sel.size() > res.size())
            res = sel;
        if (sel.size() + h.size() <= res.size())
            return;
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
        vector<int> order;
        for (auto &v : bins)
            order.insert(order.end(), v.begin(), v.end());
        for (int c = bins.size() - 1; c >= 0; c--) {
            if (sel.size() + c + 1 <= res.size())
                return;
            for (int q : bins[c]) {
                int i = order.back();
                order.pop_back();
                sel.push_back(i);
                vector<int> t;
                for (int u : order)
                    if (graph[u][i])
                        t.push_back(u);
                dfs(t);
                sel.pop_back();
            }
        }
    }
};
int main() {
    ifstream f("dist.bin", ios::binary);
    f.read((char *)dist, sizeof(dist));
    assert(f);
    vector<Row> inputs, check;
    while (true) {
        Row a, b;
        for (auto &x : a)
            cin >> x;
        for (auto &x : b)
            cin >> x;
        if (!cin)
            break;
        inputs.push_back(b);
        check.push_back(a);
    }
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < inputs.size(); i++) {
        Test t;
        auto r = t.testcode(check[i], inputs[i]);
#pragma omp critical
        {
            cout << i << " " << t.nb << " " << r.size() + 1 << endl;
        }
    }
}
