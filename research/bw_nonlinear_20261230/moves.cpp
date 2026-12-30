#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <omp.h>
#include <random>
#include <vector>
using namespace std;
constexpr int N = 65536, H = 1024;
int edges[1919];
struct Walk {
    mt19937 gen;
    unsigned short deg[N] = {};
    uint8_t on[N] = {};
    int class_sizes[64] = {};
    int order[N] = {}, where[N] = {};
    int size = 0, cap;
    vector<int> sol;
    void add(int v) {
        assert(deg[v] == 0 && !on[v]);
        class_sizes[v / H]++;
        on[v] = 1;
        where[v] = size;
        order[size++] = v;
        for (int e : edges)
            deg[e ^ v]++;
    }
    void del(int v) {
        assert(on[v]);
        class_sizes[v / H]--;
        on[v] = 0;
        order[where[v]] = order[--size];
        where[order[size]] = where[v];
        for (int e : edges)
            deg[e ^ v]--;
    }
    void fillall() {
        unsigned a = gen() | 1, b = gen();
        for (int i = 0; i < N; i++) {
            int v = (a * unsigned(i) + b) & 65535;
            if (deg[v] == 0 && !on[v] && class_sizes[v / H] < cap)
                add(v);
        }
        if (size > (int)sol.size())
            sol.assign(order, order + size);
    }
    int run(int id, int quota, int steps) {
        cap = quota;
        gen.seed(id);
        vector<int> seed = {0};
        for (int m = 0; m < 10; m++) {
            int x;
            do {
                x = gen() % 1024;
            } while (find(seed.begin(), seed.end(), x) != seed.end());
            int h = seed.size();
            for (int j = 0; j < h; j++)
                seed.push_back(seed[j] ^ x);
        }
        for (int i = 0; i < cap; i++)
            add(seed[i]);
        if (id % 2) {
            for (int i = 0; i < cap / 4; i++)
                del(order[gen() % size]);
        }
        fillall();

        for (int it = 0; it < steps; it++) {
            if (it % 640 == 639) {
                int r = 1 + gen() % (size / 2 + 1);
                while (r--)
                    del(order[gen() % size]);
                fillall();
            }
            int x = -1, k = 10000;
            int bias = gen() % 17;
            int tests = 256 + gen() % 512;
            for (int i = 0; i < tests; i++) {
                int y = gen() % N;
                if (on[y] || class_sizes[y / H] >= cap)
                    continue;
                int sc = deg[y] * 17 + gen() % (bias + 1);
                if (sc < k)
                    x = y, k = sc;
            }
            if (x < 0)
                continue;
            for (int e : edges)
                if (on[e ^ x])
                    del(e ^ x);
            add(x);
            fillall();
            if (size > 1024)
                break;
        }

        memset(on, 0, sizeof(on));
        for (int v : sol) {
            assert(!on[v]);
            for (int e : edges)
                assert(!on[v ^ e]);
            on[v] = 1;
        }
        return sol.size();
    }
};
int main(int argc, char **argv) {
    assert(argc == 3);
    for (int &i : edges) {
        cin >> i;
        assert(cin && i >= 1024 && i < N);
    }
    int n = atoi(argv[1]), steps = atoi(argv[2]);

    vector<int> result(5 * n);
    int caps[5] = {860, 768, 600, 512, 256};
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 5 * n; i++) {
        Walk w;
        result[i] = w.run(20261230 + i, caps[i % 5], steps);
        if (result[i] > 1024) {
#pragma omp critical
            {
                cout << "WIN " << i;
                for (int v : w.sol)
                    cout << " " << v;
                cout << endl;
            }
            exit(2);
        }
    }
    for (int j = 0; j < 5; j++) {
        vector<int> scores;
        for (int i = j; i < 5 * n; i += 5)
            scores.push_back(result[i]);
        sort(scores.begin(), scores.end());
        cout << "cap " << caps[j] << " min/median/max " << scores[0] << " " << scores[n / 2] << " "
             << scores[n - 1] << endl;
    }
}
