// Verify the local implication used in the K12/E7 packing bound.
// g++ -O3 -std=c++17 verify.cpp -o /tmp/e7-cover && /tmp/e7-cover
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Color = std::array<int, 7>;
using Mask = std::uint64_t;
int count(int x) { return __builtin_popcount(x); }

int distance(const Color &x, const Color &y) {
    int w = 0;
    for (int i = 0; i < 7; ++i) w += x[i] != y[i];
    return w % 3;
}

struct Label {
    int triple, pair;
    Color x;
};
std::vector<Label> labels;

bool conflict(int a, int b) {
    const auto &x = labels[a], &y = labels[b];
    int h = count(x.triple & y.triple);
    return h == 3 || (h == 2 && distance(x.x, y.x) != 2)
                  || (h == 1 && x.x == y.x);
}

void build_labels() {
    Color e[7];
    for (int j = 0; j < 7; ++j) {
        e[j].fill(2);
        e[j][j] = 0;
    }
    for (int n = 0; n < 2187; ++n) {
        Color x;
        int r = n, sum = 0, pair = 0;
        bool used = false;
        for (auto &v : x) { v = r % 3; r /= 3; sum += v; }
        if (sum % 3) continue;
        for (int i = 0; i < 7; ++i) {
            used |= (x == e[i]);
            if (distance(x, e[i]) != 2) pair |= 1 << i;
        }
        if (used) continue;
        for (int t = 0; t < 256; ++t) {
            if (count(t) != 3 || (pair & ~t)) continue;
            assert(count(pair) == 2);
            labels.push_back({t, pair, x});
        }
    }
    assert(labels.size() == 378);
    for (int i = 0; i < 378; ++i) for (int j = 0; j < i; ++j)
        if (count(labels[i].triple & labels[j].triple) == 2 &&
            !(labels[i].pair & labels[j].pair)) assert(conflict(i, j));
}

struct Choice {
    int a, b;
    int size() const { return (a >= 0) + (b >= 0); }
    bool fits(Choice y) const {
        for (int i : {a, b}) for (int j : {y.a, y.b})
            if (i >= 0 && j >= 0 && conflict(i, j)) return false;
        return true;
    }
};

struct Search {
    static constexpr int goal = 34;
    std::array<int, 7> wins;
    std::array<std::vector<Choice>, 21> jobs;
    Mask matches[21][64][21], eligible[22][21];
    int suffix[22]{};
    long long nodes = 0;
    bool possible(int i, int left) {
        ++nodes;
        if (left <= 0) return true;
        if (suffix[i] < left) return false;
        for (Mask m = eligible[i][i]; m; m &= m-1) {
            const int v = __builtin_ctzll(m);
            int need = left - jobs[i][v].size();
            if (suffix[i+1] < need) break;
            int cap = 0;
            for (int j = i+1; j < 21; ++j) {
                Mask t = eligible[i][j] & matches[i][v][j];
                eligible[i+1][j] = t;
                assert(t); // Includes the empty choice.
                cap += jobs[j][__builtin_ctzll(t)].size();
                if (cap + suffix[j+1] < need) break;
            }
            if (cap >= need && possible(i+1, need)) return true;
        }
        return false;
    }

    bool test(int pattern) {
        wins.fill(128);
        for (int i = 0; i < 7; ++i) for (int j = 0; j < i; ++j) {
            if (pattern & 1) wins[i] |= 1 << j;
            else wins[j] |= 1 << i;
            pattern >>= 1;
        }
        for (int i = 1; i < 7; ++i)
            if (count(wins[i-1]) > count(wins[i])) return false;
        int p = 0;
        for (int i = 0; i < 7; ++i) for (int j = 0; j < i; ++j) {
            int pair = (1 << i) | (1 << j);
            auto &list = jobs[p++];
            list.clear();
            std::vector<int> s;
            for (int t = 0; t < 378; ++t) if (labels[t].pair == pair &&
                (labels[t].triple & wins[i] & wins[j])) s.push_back(t);
            for (int a : s) for (int b : s) if (a < b && !conflict(a, b)) {
                list.push_back({a, b});
                for (int c : s) assert(conflict(c, a) || conflict(c, b));
            }
            for (int a : s) list.push_back({a, -1});
            list.push_back({-1, -1});
            assert(list.size() < 64);
        }
        std::sort(jobs.begin(), jobs.end(), [](const auto &a, const auto &b) {
            return a.size() < b.size();
        });
        for (int i = 20; i >= 0; --i) {
            int n = jobs[i].size();
            eligible[0][i] = (Mask(1) << n) - 1;
            suffix[i] = suffix[i+1] + jobs[i][0].size();
            for (int j = i+1; j < 21; ++j) for (int a = 0; a < n; ++a) {
                Mask u = 0;
                for (int b = 0; b < int(jobs[j].size()); ++b)
                    if (jobs[i][a].fits(jobs[j][b])) u |= Mask(1) << b;
                matches[i][a][j] = u;
            }
        }
        if (possible(0, goal)) throw "34 or more occupied triples";
        return true;
    }
};

int main() {
    build_labels();
    int checked = 0;
    Search s;
    for (int t = 0; t < (1<<21); ++t) checked += s.test(t);
    assert(checked == 11559);
    std::cout << labels.size() << " labels, " << checked << " orientations, "
              << s.nodes << " branches, no feasible set of size 34.\n";
    // Each of the three upper bounds on squared center density is less than 1/128.
    static_assert(128LL*78125 < 8LL*64*729*2*16); // (5/2)^7 / (64*729*2)
    static_assert(97*97*3 < 120*120*2);
    static_assert(128 < 2*729);
}
