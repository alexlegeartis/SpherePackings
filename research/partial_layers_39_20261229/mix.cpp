// Necessary pair tests for the two banks of affine maps in columns*.txt.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;

using List = vector<int>;
using Map = array<int, 12>;
constexpr int S = 8192, L = 32, D = L * 16 * 12;
constexpr int rows[5] = {2730, 780, 3120, 4032, 3};
using Flags = array<uint8_t, D>;
uint8_t depth[16][S];
List parts[7][L], options[16][17];
int cutoff[7][4096];

void check(bool value, const char *message) {
    if (!value)
        throw runtime_error(message);
}

int subtract(int i, int j) {
    // All five parity rows annihilate the all-ones vector.
    return ((i ^ j) & 511) + ((i / 512 - j / 512 + 12) % 12) * 512;
}

void setup() {
    cin.read(reinterpret_cast<char *>(depth), sizeof depth);
    check(bool(cin), "distance table");
    for (int m = 0; m < 16; m++)
        for (int s = 0; s < S; s++) {
            check(depth[m][s] <= 13, "depth");
            for (int i = 0; i <= depth[m][s]; i++)
                options[m][i].push_back(s);
        }
    for (int m : rows)
        check(!__builtin_parity(m), "carry");
    for (int k = 0; k <= 6; k++) {
        int count[L] = {};
        for (int x = 0; x < 4096; x++) {
            int b = 0;
            for (int j = 0; j < 5; j++)
                b += __builtin_parity(x & rows[j]) << j;
            int w = __builtin_popcount(x);
            if ((w ^ k) & 1)
                continue;
            count[b]++;
            int v = 12 * (w + 2 * max(k - w, 0)) - k * k;
            cutoff[k][x] = max(0, (96 - v + 5) / 6);
            if (cutoff[k][x])
                parts[k][b].push_back(x);
        }
        for (int b = 0; b < L; b++) {
            check(count[b] == 64, "class size");
            auto &a = parts[k][b];
            stable_sort(a.begin(), a.end(),
                        [&](int x, int y) { return cutoff[k][x] > cutoff[k][y]; });
        }
    }
}

// Fix one point of the second piece. As the first piece varies, all parity
// differences in the specified class occur. Its integral label must pass
// every cutoff with a single common syndrome offset.
bool exists(const array<int, 4096> &sums, int k, int b, int m) {
    const auto &a = parts[k][b];
    if (a.empty())
        return true;
    int x0 = a.front();
    for (int s : options[m][cutoff[k][x0]]) {
        int t = s ^ sums[x0];
        bool ok = true;
        for (int x : a)
            if (depth[m][t ^ sums[x]] < cutoff[k][x]) {
                ok = false;
                break;
            }
        if (ok)
            return true;
    }
    return false;
}

Flags test(const Map &f) {
    array<int, 4096> sums{};
    for (int i = 1; i < 4096; i++)
        sums[i] = sums[i & (i - 1)] ^ f[__builtin_ctz(i)];
    // The sample was chosen to be feasible at a single complete level, by
    // using the all-four shift when the first six bits have odd parity.
    for (int x = 1; x < 4096; x++)
        if (!__builtin_parity(x)) {
            int m = 15 * __builtin_parity(x & 63);
            check(depth[m][sums[x]] >= cutoff[0][x], "infeasible map");
        }
    Flags flags{};
    for (int k = 0; k <= 6; k++)
        for (int b = 0; b < L; b++)
            for (int m = 0; m < 16; m++) {
                int id = k * 512 + 32 * m + b;
                if (exists(sums, k, b, m))
                    flags[id] = flags[subtract(0, id)] = 1;
            }
    return flags;
}

struct Search {
    Flags allowed{};
    int calls = 0;
    bool edge(int a, int b) const { return allowed[subtract(a, b)]; }

    // Each greedy color class is independent. A clique meeting the last
    // class can be exhausted by fixing its last vertex in this order.
    bool has_clique(List a, int need) {
        calls++;
        if (need <= 1)
            return !a.empty();
        if (int(a.size()) < need)
            return false;
        List order;
        int ncolors = 0, stop = 0;
        while (!a.empty()) {
            List independent, rest;
            for (int i : a) {
                bool collides = false;
                for (int j : independent)
                    if (edge(i, j)) {
                        collides = true;
                        break;
                    }
                (collides ? rest : independent).push_back(i);
            }
            order.insert(order.end(), independent.begin(), independent.end());
            if (++ncolors < need)
                stop = order.size();
            a.swap(rest);
        }
        while (int(order.size()) > stop) {
            int i = order.back();
            order.pop_back();
            List next;
            for (int j : order)
                if (edge(i, j))
                    next.push_back(j);
            // Preserve a deterministic ascending order for the next coloring.
            sort(next.begin(), next.end());
            if (has_clique(next, need - 1))
                return true;
        }
        return false;
    }

    void verify() {
        check(!allowed[0], "loop");
        List vertices;
        for (int i = 1; i < D; i++) {
            check(allowed[i] == allowed[subtract(0, i)], "symmetry");
            if (allowed[i])
                vertices.push_back(i);
        }
        // Translate a putative 65-piece clique so one vertex is at the origin.
        check(!has_clique(vertices, 64), "unresolved size 65");
        cout << "  Neighbors " << vertices.size() << ", search nodes " << calls
             << ", at most 64 pieces of 64 sites" << endl;
    }
};

int main(int argc, char **argv) {
    check(argc == 2, "columns file");
    setup();
    vector<Map> cases;
    ifstream input(argv[1]);
    Map f;
    while (input >> f[0]) {
        for (int i = 1; i < 12; i++)
            input >> f[i];
        check(bool(input), "columns");
        for (int j : f)
            check(j >= 0 && j < S, "column range");
        cases.push_back(f);
    }
    check(input.eof() && (cases.size() == 2950 || cases.size() == 2482), "sample size");
    cout << "  Column lists " << cases.size() << endl;
    Search graph;
#pragma omp parallel
    {
        Flags local{};
#pragma omp for schedule(dynamic)
        for (int i = 0; i < int(cases.size()); i++) {
            auto a = test(cases[i]);
            for (int j = 0; j < D; j++)
                local[j] |= a[j];
        }
#pragma omp critical
        {
            for (int j = 0; j < D; j++)
                graph.allowed[j] |= local[j];
        }
    }
    // Relax orientations of the four masks, keeping only their weight.
    for (int i = 0; i < D; i++)
        if (graph.allowed[i])
            for (int j = 0; j < 16; j++)
                if (__builtin_popcount(j) == __builtin_popcount((i >> 5) & 15))
                    graph.allowed[(i & ~480) + 32 * j] = 1;
    graph.verify();
}
