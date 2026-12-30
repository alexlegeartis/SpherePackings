#include "spectral.hpp"
#include <cstring>
struct Failure {
    int a[1024], n;
};
Failure fail[96];

constexpr int SIZE = 2048, blocks = SIZE / 64;
struct bit {
    uint64_t w[blocks];
    void set(int x) { w[x >> 6] |= 1ull << (x & 63); }
    void remove(int x) { w[x >> 6] &= ~(1ull << (x & 63)); }

    int size() {
        int n = 0;
        for (auto word : w)
            n += __builtin_popcountll(word);
        return n;
    }
};
struct Work {
    int c[32];
    long long nodes = 0;
    int maxd = 0;
    uint8_t idx[1024], ok[SIZE];
    bit adj[SIZE];
    bool dfs(int depth, bit b) {
        nodes++;
        maxd = max(maxd, depth);
        int need = 32 - depth;
        if (!need)
            return true;
        if (b.size() < need)
            return false;
        int order[SIZE], n = 0;
        bit left = b;
        for (int j = 1;; j++) {
            // One independent colour class per iteration. A clique of the
            // requested size uses a vertex with colour at least need.
            bool any = false;
            bit avail = left;
            for (int k = 0; k < blocks; k++) {
                if (!avail.w[k])
                    continue;
                any = true;
                while (avail.w[k]) {
                    int i = 64 * k + __builtin_ctzll(avail.w[k]);
                    if (j >= need)
                        order[n++] = i;
                    left.remove(i);
                    avail.remove(i);
                    for (int m = k; m < blocks; m++)
                        avail.w[m] &= ~adj[i].w[m];
                }
            }
            if (!any)
                break;
        }
        while (n) {
            int v = order[--n];
            b.remove(v);
            c[depth] = v;
            bit b2;
            for (int j = 0; j < blocks; j++)
                b2.w[j] = b.w[j] & adj[v].w[j];
            if (dfs(depth + 1, b2))
                return true;
        }
        return false;
    }
    void test(mt19937 &rng) {
        int row[10];
        idx[0] = 0;
        for (int i = 0; i < 10; i++) {
            row[i] = i < 5 ? 1 << i : rng() % 32;
            for (int j = 0; j < 1 << i; j++)
                idx[j + (1 << i)] = row[i] ^ idx[j];
        }
        memset(ok, 1, sizeof(ok));
        for (int j = 0; j < 64; j++) {
            auto &f = fail[(j & 31) + 2 * (j & 32)];
            for (int t = 0; t < f.n; t++)
                ok[j * 32 + idx[f.a[t]]] = 0;
        }
        bit all = {};
        int ix[SIZE], len = 0;
        for (int i = 0; i < SIZE; i++)
            if (ok[i]) {
                all.set(i);
                ix[len++] = i;
            }
        for (int p = 0; p < len; p++) {
            int v = ix[p];
            adj[v] = {};
            for (int i = 0; i < len; i++)
                if (ok[v ^ ix[i]])
                    adj[v].set(ix[i]);
        }
        if (dfs(0, all)) {
#pragma omp critical
            {
                cout << "WIN ";
                for (auto a : row)
                    cout << a << " ";
                cout << ": ";
                for (int a : c)
                    cout << a << " ";
                cout << endl;
            }
            exit(2);
        }
    }
};
int main(int argc, char **argv) {
    assert(argc == 2);
    prepare();
    for (int y = 0; y < 96; y++)
        for (int j = 0; j < 1024; j++)
            if (F[(y << 10) + j] > 0)
                fail[y].a[fail[y].n++] = j;
    int n = atoi(argv[1]);
    long long steps = 0;
    int mx = 0;
#pragma omp parallel reduction(+ : steps) reduction(max : mx)
    {
        Work w;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < n; i++) {
            mt19937 rng(i);
            w.test(rng);
        }
        steps += w.nodes;
        mx = w.maxd;
    }
    cout << "n " << n << " nodes " << steps << " maxd " << mx << endl;
}
