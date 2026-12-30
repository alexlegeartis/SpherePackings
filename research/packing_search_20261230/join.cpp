// Exact joins of small sets of MW92 normals using signed integral projections.
// See README for the inner product inequalities and the ordering of the tuples.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <utility>
#include <vector>
using namespace std;
using ll = int64_t;
static_assert(sizeof(int) == 4);

namespace group4 {
extern "C" int get4(int n, const ll *k, int r, const int *nb, ll fixed, int *out, int cap) {
    int l = 0, shift = 0;
    while ((1u << shift) < unsigned(n * 3))
        shift++;
    int mask = (1u << shift) - 1;
    vector<int> table(mask + 1, -1), chain(n);
    auto hash = [&](uint64_t w) { return int((w * 11400714819323198485ull) >> (64 - shift)); };
    for (int i = 0; i < n; i++) {
        int b = hash(k[i]);
        chain[i] = table[b];
        table[b] = i;
    }
#pragma omp parallel for reduction(+ : l) schedule(dynamic, 2)
    for (int ii = 0; ii < r; ii++) {
        int i = nb[ii];
        for (int j = 0; j < n; j++) {
            if (j == i)
                continue;
            ll value = -fixed - k[i] - k[j];
            for (int p = table[hash(value)]; p != -1; p = chain[p]) {
                if (p <= j || p == i || k[p] != value)
                    continue;
#pragma omp critical
                {
                    if (cap > 0) {
                        --cap;
                        out[3 * cap] = i;
                        out[3 * cap + 1] = j;
                        out[3 * cap + 2] = p;
                    }
                }
                l++;
            }
        }
    }
    return l;
}

} // namespace group4

namespace group5 {
struct Node {
    ll key;
    int a, d, next;
};
struct Result {
    int a, b, c, d;
};
static_assert(sizeof(Result) == 4 * sizeof(int));
extern "C" int get5(int n, const ll *k, const int *dot, int m, ll fixed, Result *out, int cap) {
    vector<vector<int>> buckets(401);
    int minv = 0;
    for (int i = 0; i < n; i++) {
        buckets[200 + dot[i]].push_back(i);
        minv = min(minv, dot[i]);
    }
    auto get = [&](int i) -> const vector<int> & { return buckets[200 + i]; };
    int l = 0;
#pragma omp parallel for reduction(+ : l) schedule(dynamic, 1)
    for (int s = 2 * minv; s <= -minv * 2; s++) {
        // a<=b<=c<=d by scalar product with anchor; a+d=s, b+c=-m-s.
        int t = -m - s;
        if (t < 2 * minv || t > -2 * minv)
            continue;
        vector<pair<int, int>> ad, bc;
        long long n1 = 0, n2 = 0;
        for (int a = minv; 4 * a <= -m; a++) {
            int d = s - a;
            if (d < minv || d > -minv || 2 * d < t || 2 * a > t || 4 * d < -m)
                continue;
            n1 += get(a).size() * get(d).size();
            ad.emplace_back(a, d);
        }
        for (int b = minv; 2 * b <= t && 3 * b <= -m - minv; b++) {
            int c = t - b;
            if (c < minv || c > -minv || c > s - minv)
                continue;
            n2 += get(b).size() * get(c).size();
            bc.emplace_back(b, c);
        }
        if (!n1 || !n2)
            continue;
        int shift = 0;
        while ((1ll << shift) < n1 * 2)
            shift++;
        assert(shift > 0 && shift < 31);
        vector<int> table(1u << shift, -1);
        std::vector<Node> nodes;
        nodes.reserve(n1);
        auto hash = [&](uint64_t w) { return int((w * 11400714819323198485ull) >> (64 - shift)); };
        for (auto [a, d] : ad)
            for (int i : get(a))
                for (int j : get(d))
                    if (i != j) {
                        ll v = k[i] + k[j];
                        if (!v)
                            continue;
                        int b = hash(v);
                        nodes.push_back({v, i, j, table[b]});
                        table[b] = nodes.size() - 1;
                    }
        for (auto [b, c] : bc)
            for (int i : get(b))
                for (int j : get(c))
                    if (i != j) {
                        ll v = -fixed - k[i] - k[j];
                        if (v == -fixed)
                            continue;
                        for (int p = table[hash(v)]; p != -1; p = nodes[p].next) {
                            auto &e = nodes[p];
                            if (e.key != v || e.a == i || e.a == j || e.d == i || e.d == j ||
                                dot[e.a] > b || dot[e.d] < c)
                                continue;
                            if (k[e.a] == -k[i] || k[e.a] == -k[j] || k[e.d] == -k[i] ||
                                k[e.d] == -k[j])
                                continue;
#pragma omp critical
                            {
                                if (cap > 0)
                                    out[--cap] = {e.a, i, j, e.d};
                            }
                            l++;
                        }
                    }
    }
    return l;
}

} // namespace group5

namespace group6 {
struct Triple {
    int a, b, c;
};
struct Node {
    int d, e, next;
};
struct Result {
    int a, b, c, d, e;
};
static_assert(sizeof(Result) == 5 * sizeof(int));
extern "C" int get6(int n, const ll *k, const int *dot, int m, ll fixed, const signed char *ip,
                    int bound, Result *out, int cap) {
    const int N = 256;
    const int nt = omp_get_max_threads();
    assert(is_sorted(dot, dot + n));
    auto pair_ok = [&](int a, int b) {
        return ip[(size_t)a * n + b] <= bound && ip[(size_t)a * n + b] >= -101;
    };
    // From the five sorted entries, match the first three with the last two.
    vector<vector<int>> adj(n);
    vector<array<vector<Triple>, N>> query(nt);
    vector<array<vector<pair<int, int>>, N>> pairs(nt);
#pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < n; i++) {
        auto &pp = pairs[omp_get_thread_num()];
        for (int j = i + 1; j < n; j++)
            if (pair_ok(i, j)) {
                int s = -dot[i] - dot[j];
                if (s * 5 <= 2 * m) {
                    if (3 * dot[i] + dot[i] + dot[j] >= -m)
                        pp[s].push_back({i, j});
                }
                if (3 * dot[j] + 2 * dot[i] <= -m)
                    adj[i].push_back(j);
            }
    }
#pragma omp parallel for schedule(dynamic)
    for (int a = 0; a < n; a++) {
        if (5 * dot[a] > -m)
            continue;
        auto &qq = query[omp_get_thread_num()];
        const auto &h = adj[a];
        for (int i = 0; i < (int)h.size(); i++) {
            int b = h[i];
            if (dot[a] + 4 * dot[b] > -m)
                break;
            for (int j = i + 1; j < (int)h.size(); j++) {
                int c = h[j];
                if (dot[a] + dot[b] + 3 * dot[c] > -m)
                    break;
                int s = m + dot[a] + dot[b] + dot[c];
                if (s < -2 * bound || !pair_ok(b, c))
                    continue;
                qq[s].push_back({a, b, c});
            }
        }
    }
    int l = 0;

#pragma omp parallel for schedule(dynamic) reduction(+ : l)
    for (int s = 0; s < N; s++) {
        int np = 0;
        ll nq = 0;
        for (auto &p : pairs)
            np += p[s].size();
        for (auto &p : query)
            nq += p[s].size();
        if (np == 0 || nq == 0)
            continue;
        int shift = 1;
        while ((1ll << shift) < 2 * np)
            shift++;
        assert(shift > 0 && shift < 31);
        vector<int> table(1u << shift, -1);
        vector<Node> nodes;
        nodes.reserve(np);
        auto hash = [&](uint64_t w) { return int((w * 11400714819323198485ull) >> (64 - shift)); };
        for (auto &p : pairs)
            for (auto [d, e] : p[s]) {
                int bin = hash(k[d] + k[e]);
                nodes.push_back({d, e, table[bin]});
                table[bin] = nodes.size() - 1;
            }

        for (auto &p : query)
            for (auto [a, b, c] : p[s]) {
                ll val = -fixed - k[a] - k[b] - k[c];
                for (int j = table[hash(val)]; j != -1; j = nodes[j].next) {
                    auto [d, e, next] = nodes[j];
                    if (d <= c || k[d] + k[e] != val)
                        continue;
                    if (!pair_ok(a, d) || !pair_ok(b, d) || !pair_ok(c, d) || !pair_ok(a, e) ||
                        !pair_ok(b, e) || !pair_ok(c, e))
                        continue;
#pragma omp critical
                    {
                        if (cap > 0)
                            out[--cap] = {a, b, c, d, e};
                    }
                    l++;
                }
            }
    }

    return l;
}

} // namespace group6

namespace group7 {
struct Triple {
    uint16_t a, b, c;
};
struct Result {
    int a, b, c, d, e, f;
};
static_assert(sizeof(Result) == 6 * sizeof(int));
extern "C" int get7(int n, const ll *k, const int *dot, int m, ll fixed, const signed char *ip,
                    int bound, Result *out, int cap, int parts, int part) {
    const int N = 256, nt = omp_get_max_threads();
    assert(is_sorted(dot, dot + n) && n <= 65535);
    if (n < 6)
        return 0;
    // Pair the first and two last entries with the three middle entries.
    int lo = -55;
    auto pair_ok = [&](int a, int b) {
        int x = ip[(size_t)a * n + b];
        return x <= bound && x >= lo;
    };
    vector<array<vector<Triple>, N>> query(nt), pairs(nt);
#pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < n; i++) {
        vector<int> h;
        for (int a = i + 1; a < n; a++)
            if (pair_ok(i, a))
                h.push_back(a);
        auto &qq = query[omp_get_thread_num()];
        auto &pp = pairs[omp_get_thread_num()];
        int x = dot[i];
        for (int a = 0; a < (int)h.size(); a++) {
            int j = h[a], y = dot[j];
            int from = -m - x - 4 * y;
            for (int b = a + 1; b < (int)h.size(); b++) {
                int c = h[b];
                if (!pair_ok(j, c))
                    continue;
                int z = dot[c], s = -x - y - z;
                if (s % parts == part && 4 * x + y + z <= -m && z >= from && s >= 3 * (-bound) &&
                    s <= m + 3 * bound)
                    pp[s].push_back({uint16_t(i), uint16_t(j), uint16_t(c)});
                if ((m - s) % parts == part && lo + x + y + 3 * z <= -m &&
                    -m <= 2 * x + y + z + 2 * bound && s >= 3 * (-bound) && s <= m + 3 * bound)
                    qq[m - s].push_back({uint16_t(i), uint16_t(j), uint16_t(c)});
            }
        }
    }
    int l = 0;

#pragma omp parallel for schedule(dynamic) reduction(+ : l)
    for (int s = 0; s < N; s++) {
        int np = 0;
        ll nq = 0;
        for (auto &p : pairs)
            np += p[s].size();
        for (auto &p : query)
            nq += p[s].size();
        if (np == 0 || nq == 0)
            continue;
        int shift = 1;
        while ((1ll << shift) < 2 * np)
            shift++;
        assert(shift > 0 && shift < 31);
        vector<int> table(1u << shift, -1), chain;
        vector<Triple> ns;
        ns.reserve(np);
        chain.reserve(np);
        auto hash = [&](uint64_t w) { return int((w * 11400714819323198485ull) >> (64 - shift)); };
        for (auto &p : pairs) {
            for (auto t : p[s]) {
                int bin = hash(k[t.a] + k[t.b] + k[t.c]);
                ns.push_back(t);
                chain.push_back(table[bin]);
                table[bin] = ns.size() - 1;
            }
            vector<Triple>().swap(p[s]);
        }
        for (auto &p : query) {
            for (auto [b, c, d] : p[s]) {
                ll val = -fixed - k[b] - k[c] - k[d];
                for (int j = table[hash(val)]; j != -1; j = chain[j]) {
                    auto [a, e, f] = ns[j];
                    if (a >= b || d >= e || k[a] + k[e] + k[f] != val)
                        continue;
                    bool ok = true;
                    for (int u : {a, e, f})
                        for (int v : {b, c, d})
                            if (!pair_ok(u, v))
                                ok = false;
                    if (!ok)
                        continue;
#pragma omp critical
                    {
                        if (cap > 0)
                            out[--cap] = {a, b, c, d, e, f};
                    }
                    l++;
                }
            }
            vector<Triple>().swap(p[s]);
        }
    }
    return l;
}

} // namespace group7
