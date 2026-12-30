#include "spectral.hpp"
// Choose seven independent generators of S. Use all individually compatible
// labels in W, whether or not a complete coset will be present at the end.
// Pin a pair of labels at a safe q=1 difference, then search one label at a time.
struct Trial {
    mt19937 gen;
    vector<int> H, vertices;
    vector<vector<int>> edges;
    vector<int> order, where, deg, best;
    void setup() {
        H = {0};
        int rows[3];
        for (int j = 0; j < 3; j++)
            rows[j] = (1 << j) ^ (gen() % 128 << 3);
        for (int x = 1; x < 1024; x++) {
            if (!parity(x & rows[0]) && !parity(x & rows[1]) && !parity(x & rows[2]))
                H.push_back(x);
        }
        assert(H.size() == 128);
        int b[8] = {};
        for (int j = 1; j < 8; j++)
            b[j] = b[j & (j - 1)] ^ rows[ct(j)];
        vertices.clear();
        for (int j : b)
            for (int r = 0; r < 128; r++)
                for (int a = 0; a < 8; a++) {
                    int x = (j << 17) ^ (r << 10) ^ a;
                    if (!x)
                        continue;
                    bool ok = true;
                    for (int h : H)
                        if (F[x ^ h] >= 0) {
                            ok = false;
                            break;
                        }
                    if (ok)
                        for (int h : H)
                            vertices.push_back(x ^ h);
                }
    }
    void add(int v) {
        assert(!deg[v] && where[v] < 0);
        where[v] = order.size();
        order.push_back(v);
        for (int a : edges[v])
            deg[a]++;
    }
    void remove(int v) {
        int p = where[v];
        assert(p >= 2);
        where[order.back()] = p;
        order[p] = order.back();
        where[v] = -1;
        order.pop_back();
        for (int a : edges[v])
            deg[a]--;
    }
    void fillall() {
        int n = vertices.size(), offset = gen() % n;
        for (int i = 0; i < n; i++) {
            int v = (i + offset) % n;
            if (!deg[v] && where[v] < 0)
                add(v);
        }
        if (order.size() > best.size())
            best = order;
    }
    int run(int id, int steps) {
        gen.seed(324780 + id);
        int x = -1, y = -1;
        while (x < 0) {
            setup();
            int n = vertices.size();
            for (int k = 0; k < 2000; k++) {
                int i = gen() % n, j = gen() % n;
                if (F[vertices[i] ^ vertices[j]] == -297) {
                    x = i;
                    y = j;
                    break;
                }
            }
        }
        int n = vertices.size();
        // Discard the neighbours of both pinned labels.
        vector<int> allowed = {vertices[x], vertices[y]};
        for (int v : vertices)
            if (F[v ^ vertices[x]] < 0 && F[v ^ vertices[y]] < 0)
                allowed.push_back(v);
        vertices.swap(allowed);
        n = vertices.size();
        edges.resize(n);
        where.assign(n, -1);
        deg.resize(n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++)
                if (F[vertices[i] ^ vertices[j]] > 0) {
                    edges[i].push_back(j);
                    edges[j].push_back(i);
                }
        add(0);
        add(1);
        fillall();
        for (int t = 0; t < steps; t++) {
            if (t % 128 == 127) {
                int a = gen() % (1 + order.size() / 2);
                while (a-- && order.size() > 2)
                    remove(order[2 + gen() % (order.size() - 2)]);
                fillall();
            }
            int v = -1, score = 100000;
            for (int k = 0; k < 256; k++) {
                int j = gen() % n;
                if (where[j] >= 0)
                    continue;
                int s = deg[j] * 4 + gen() % 6;
                if (s < score)
                    v = j, score = s;
            }
            if (v < 0)
                continue;
            for (int a : edges[v])
                if (where[a] >= 0)
                    remove(a);
            add(v);
            fillall();
            if (best.size() + 128 > 1024)
                break;
        }
        vector<int> C = H;
        for (int v : best)
            C.push_back(vertices[v]);
        for (int i = 0; i < int(C.size()); i++)
            for (int k = 0; k < i; k++)
                assert(F[C[i] ^ C[k]] < 0);
        if (C.size() > 1024) {
#pragma omp critical
            {
                cout << "WIN";
                for (int v : C)
                    cout << " " << to_label(v);
                cout << endl;
            }
            exit(2);
        }
        return C.size();
    }
};
int main(int argc, char **argv) {
    assert(argc == 3);
    prepare();
    int n = atoi(argv[1]), steps = atoi(argv[2]);
    vector<int> sizes(n);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < n; i++) {
        Trial t;
        sizes[i] = t.run(i, steps);
    }
    sort(sizes.begin(), sizes.end());
    cout << "Rank 7 retained, one safe q=1 pair pinned, trials " << n << ", moves " << steps
         << ", min/median/max " << sizes[0] << " " << sizes[n / 2] << " " << sizes[n - 1] << endl;
}
