// Integer test of the 39-dimensional E7^4 and A11 layer construction.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

using namespace std;
using List = vector<int>;
using Byte = uint8_t;
using Mask = array<int, 4>;
constexpr int M = 8192;
struct alignas(32) Table {
    Byte d[M];
};
void check(bool a, const char *text) {
    if (!a)
        throw runtime_error(text);
}
int phase[128], tag[4][128], w[256][128];
constexpr int columns[] = {1, 7, 8, 27, 38, 44, 82};
constexpr int F[][7] = {{2, -1, -1, 0, -1, 0, 0}, {0, 3, -1, 0, -1, 0, 0},
                        {0, 0, 4, -3, -2, 0, 0},  {0, 0, 0, 5, -2, 0, 0},
                        {0, 0, 0, 0, 4, -5, 0},   {0, 0, 0, 0, 0, 3, -4},
                        {0, 0, 0, 0, 0, 0, 1}};
constexpr int weight[] = {30, 10, 5, 3, 3, 5, 40};
int minimum[2][16384], v[7];
int gf(int x, int y) {
    int r = 0;
    for (; y; y >>= 1) {
        if (y & 1)
            r ^= x;
        x *= 2;
        if (x & 64)
            x ^= 67;
    }
    return r;
}
// y=2x for even masks, y=4x for odd ones. 60 G = F^t diag(weight) F.
void local(int i, int norm, int odd) {
    if (i < 0) {
        int key = 0;
        for (int j = 0; j < 7; j++) {
            int u = v[j] - (odd * ((82 >> j) & 1));
            key |= ((u / (odd + 1)) & 3) << (2 * j);
        }
        check(norm % (60 * (1 + odd)) == 0, "residue denominator");
        auto &z = minimum[odd][key];
        z = min(z, norm / (60 * (1 + odd)));
        return;
    }
    int b = 0;
    for (int k = i + 1; k < 7; k++)
        b += F[i][k] * v[k];
    int cap = 60 * (odd ? 112 : 24);
    // Every admissible y_i lies on one of the two monotone rays.
    int start = (-b) / F[i][i];
    for (int dir : {1, -1}) {
        for (int a = start - (dir < 0);; a += dir) {
            int r = F[i][i] * a + b;
            int t = norm + weight[i] * r * r;
            if (t > cap && a != start)
                break;
            if (t > cap || (odd && ((a ^ (82 >> i)) & 1)))
                continue;
            v[i] = a;
            local(i - 1, t, odd);
        }
    }
}
void tables() {
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) {
            int x = 0;
            for (int k = 0; k < 7; k++)
                x += weight[k] * F[k][i] * F[k][j];
            int a = min(i, j), b = max(i, j);
            bool edge = (a == 0 && (b == 1 || b == 2 || b == 4)) || (a == 2 && b == 3) ||
                        (a == 4 && b == 5) || (a == 5 && b == 6);
            check(x == 60 * (i == j ? 2 : edge ? -1 : 0), "E7 identity");
        }
    for (int a : {0, 1}) {
        fill_n(minimum[a], 16384, 1000);
        local(6, 0, a);
        check(*max_element(minimum[a], minimum[a] + 16384) <= (a ? 56 : 24),
              "local coverage");
    }
    bool seen[128]{};
    for (int t = 0; t < 128; t++) {
        for (int j = 0; j < 7; j++)
            if (t >> j & 1)
                phase[t] ^= columns[j];
        check(!seen[phase[t]], "phase bijection");
        seen[phase[t]] = true;
    }
    for (int m = 0; m < 256; m++)
        for (int t = 0; t < 128; t++) {
            int key = 0;
            for (int j = 0; j < 7; j++)
                key |= (((m >> j) & 1) + 2 * ((phase[t] >> j) & 1)) << (2 * j);
            w[m][t] = (m < 128 ? 2 : 1) * minimum[m >> 7][key];
        }
}

// Simultaneous maps on four blocks. Only the six-bit field digit is
// used for pruning. The cost identities below justify this projection.
using Map = array<int, 64>;
vector<array<Map, 2>> actions;
void symmetries() {
    constexpr int f[] = {0, 1, 14, 15, 22, 23, 24, 25};
    int q[128], least[64];
    for (int i = 0; i < 128; i++)
        q[i] = (w[0][i] / 16) % 2;
    for (int i = 0; i < 64; i++) {
        int j = 128 + phase[i];
        least[i] = *min_element(w[j], w[j] + 128);
    }
    for (int a : f)
        for (int b : f)
            for (int c : f)
                for (int d : f) {
                    if ((gf(a, d) ^ gf(b, c)) != 1)
                        continue;
                    Map t{}, odd{};
                    for (int x : f)
                        for (int y : f)
                            t[x ^ gf(2, y)] =
                                gf(a, x) ^ gf(b, y) ^ gf(2, gf(c, x) ^ gf(d, y));
                    int p[128];
                    bool used[128]{};
                    for (int i = 0; i < 128; i++) {
                        int j = t[i & 63];
                        p[i] = j + 64 * (q[j] ^ q[i]);
                        check(!used[p[i]], "symmetry bijection");
                        used[p[i]] = true;
                    }
                    for (int i = 0; i < 128; i++)
                        for (int j = 0; j < 128; j++)
                            check(p[i ^ j] == (p[i] ^ p[j]), "linearity");
                    check(p[64] == 64, "radical");
                    for (int i = 0; i < 64; i++)
                        for (int u : f)
                            check(t[gf(i, u)] == gf(t[i], u), "slopes");
                    int found = 0;
                    for (int h = 0; h < 64; h++) {
                        bool ok = true;
                        for (int i = 0; i < 64; i++)
                            if (least[i] != least[t[i] ^ h]) {
                                ok = false;
                                break;
                            }
                        if (ok) {
                            found++;
                            for (int i = 0; i < 64; i++)
                                odd[i] = t[i] ^ h;
                        }
                    }
                    check(found == 1, "odd action");
                    for (int type : {0, 1})
                        for (int i = 0; i < 128; i++) {
                            int src = phase[i] + 128 * type;
                            int dest =
                                type ? 128 + phase[odd[i & 63] + (i & 64)] : phase[p[i]];
                            bool valid = false;
                            for (int k = 0; k < 128 && !valid; k++) {
                                valid = true;
                                for (int y = 0; y < 128; y++)
                                    if (w[src][y] != w[dest][p[y] ^ k]) {
                                        valid = false;
                                        break;
                                    }
                            }
                            check(valid, "local transport");
                        }
                    actions.push_back({t, odd});
                }
    check(actions.size() == 504, "symmetry count");
}
vector<Mask> reps;
void visit(int i, int flags, Mask m, const List &fixing) {
    if (i == 4) {
        reps.push_back(m);
        return;
    }
    int type = (flags >> i) & 1;
    for (int b = 0; b < (type ? 64 : 128); b++) {
        List next;
        bool ok = true;
        for (int g : fixing) {
            int z = actions[g][type][b & 63];
            if (z < (b & 63)) {
                ok = false;
                break;
            }
            if (z == (b & 63))
                next.push_back(g);
        }
        if (!ok)
            continue;
        m[i] = phase[b] + 128 * type;
        visit(i + 1, flags, m, next);
    }
}

#ifdef __AVX2__
alignas(32) Byte shuf[16][32];
#endif
void extend(const Byte *src, Byte *dest, int block, int b) {
    fill_n(dest, M, Byte(240));
    for (int i = 0; i < 128; i++) {
        int key = tag[block][i], cost = w[b][i];
#ifdef __AVX2__
        auto shuffle = _mm256_load_si256((const __m256i *)shuf[key & 15]);
        auto v = _mm256_set1_epi8(char(cost));
        for (int j = 0; j < M; j += 32) {
            auto x = _mm256_load_si256((const __m256i *)(src + ((j ^ key) & ~31)));
            if (key & 16)
                x = _mm256_permute2x128_si256(x, x, 1);
            auto y = _mm256_add_epi8(_mm256_shuffle_epi8(x, shuffle), v);
            auto r = (__m256i *)(dest + j);
            _mm256_store_si256(r, _mm256_min_epu8(_mm256_load_si256(r), y));
        }
#else
        for (int j = 0; j < M; j++)
            dest[j] = min<int>(dest[j], src[j ^ key] + cost);
#endif
    }
}
constexpr int choose[9][5] = {{1},
                              {1, 1},
                              {1, 2, 1},
                              {1, 3, 3, 1},
                              {1, 4, 6, 4, 1},
                              {1, 5, 10, 10, 5},
                              {1, 6, 15, 20, 15},
                              {1, 7, 21, 35, 35},
                              {1, 8, 28, 56, 70}};
struct Profile {
    Table h[2];
};
Table integral;
vector<Profile> active[5];
void filter(const Profile &h) {
    for (int k = 1; k <= 4; k++) {
        int cutoff = k == 1 ? 52 : k == 2 ? 48 : k == 3 ? 45 : 43;
        int support[2] = {};
        for (int i : {0, 1})
            for (auto v : h.h[i].d)
                support[i] += v >= cutoff;
        bool use = false;
        for (int n = 6; n <= 8; n++) {
            int size[2] = {};
            for (int j = 0; j <= k; j++)
                size[j & 1] += choose[n][k - j] * choose[12 - n][j];
            // A repeated syndrome forces disjoint four-subsets.
            int mult = k < 4 ? 1 : 3;
            if (support[0] * mult >= size[0] && support[1] * mult >= size[1])
                use = true;
        }
        if (use) {
            check(k >= 2, "unexpected short gap");
#pragma omp critical
            active[k].push_back(h);
        }
    }
}
void scan(int which) {
    int sl[2][4] = {{1, 14, 15, 22}, {0, 1, 14, 15}};
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < 128; i++)
            tag[j][i] = (i & 63) + 64 * gf(sl[which][j], i & 63) + 4096 * (i >> 6);
#ifdef __AVX2__
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 32; j++)
            shuf[i][j] = (j ^ i) & 15;
#endif
    // Exclude nonzero words of weight less than 8 in the kernel.
    // A nonzero phase tuple with a nonzero field digit needs at least
    // three such digits. Hence the only threat comes from three roots.
    check(w[0][64] == 48, "radical weight");
    for (int i = 1; i < 128; i++)
        check(w[0][i] >= 16, "nontrivial phase");
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            for (int k = j + 1; k < 4; k++) {
                for (int a = 1; a < 128; a++)
                    if (w[0][a] == 16)
                        for (int b = 1; b < 128; b++)
                            if (w[0][b] == 16)
                                for (int c = 1; c < 128; c++)
                                    if (w[0][c] == 16)
                                        check((tag[i][a] ^ tag[j][b] ^ tag[k][c]) != 0,
                                              "three roots");
            }
    vector<Table> pairs(256 * 256);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 256; i++)
        for (int j = 0; j < 256; j++) {
            auto h = pairs[256 * i + j].d;
            fill_n(h, M, Byte(240));
            for (int a = 0; a < 128; a++)
                for (int b = 0; b < 128; b++) {
                    int s = tag[0][a] ^ tag[1][b];
                    h[s] = min<int>(h[s], w[i][a] + w[j][b]);
                }
            check(*max_element(h, h + M) <= 112, "pair coverage");
        }
    for (auto &a : active)
        a.clear();
#pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < int(reps.size()); i++) {
        auto m = reps[i];
        Profile h;
        Table temp;
        for (int side : {0, 1}) {
            int r = 82 * side;
            const auto &p = pairs[256 * (m[0] ^ r) + (m[1] ^ r)];
            extend(p.d, temp.d, 2, m[2] ^ r);
            extend(temp.d, h.h[side].d, 3, m[3] ^ r);
        }
        if (i == 0)
            integral = h.h[0];
        for (auto x : h.h[0].d)
            check(x <= 56, "shift deeper than 7");
        filter(h);
    }
    cout << "Model " << which
         << ", viable profiles after counting, gap 1 = 0, gap 3 = " << active[3].size()
         << ", gap 4 = " << active[4].size() << endl;
}

// A side is a collection of integral labels with the same coefficient of R.
struct Side {
    List sums[5];
    explicit Side(const List &c) {
        for (int m = 0; m < (1 << c.size()); m++) {
            int k = __builtin_popcount(m);
            if (k > 4)
                continue;
            int t = 0;
            for (int a = m; a; a &= a - 1)
                t ^= c[__builtin_ctz(a)];
            sums[k].push_back(t);
        }
        for (auto &x : sums) {
            sort(x.begin(), x.end());
            x.erase(unique(x.begin(), x.end()), x.end());
        }
    }
};
vector<Side> sides[9];
bool canonical(const List &c) {
    for (int s : c) {
        List z = c;
        for (int &x : z)
            x ^= s;
        sort(z.begin(), z.end());
        if (z < c)
            return false;
    }
    return true;
}
void expand(List &c, const List &candidates) {
    check(c.size() <= 8, "side of size 9");
    if (c.size() >= 4 && canonical(c))
        sides[c.size()].emplace_back(c);
    for (int u : candidates) {
        List next;
        for (int v : candidates)
            if (v > u && integral.d[u ^ v] >= 48)
                next.push_back(v);
        c.push_back(u);
        expand(c, next);
        c.pop_back();
    }
}
struct Allowed {
    const Table &table;
    int cutoff;
    List support;
    Allowed(const Profile &h, int side, int k) : table(h.h[side]), cutoff(k == 3 ? 45 : 43) {
        for (int i = 0; i < M; i++)
            if (table.d[i] >= cutoff)
                support.push_back(i);
    }
    bool full() const { return support.size() == M; }
    bool fits(int r, const List &a) const {
        for (int x : a)
            if (table.d[r ^ x] < cutoff)
                return false;
        return true;
    }
    bool fits(int r, const List &a, const List &b) const {
        for (int x : a)
            if (!fits(r ^ x, b))
                return false;
        return true;
    }
    List possible(const List &a) const {
        if (full())
            return {0};
        List out;
        for (int v : support)
            if (fits(v ^ a[0], a))
                out.push_back(v ^ a[0]);
        return out;
    }
};
struct Choice {
    const Side *side;
    List pairs, triples;
};
bool passes(int k, int parity, const Allowed &t, const Choice &a, const Choice &b) {
    if (t.full())
        return true;
    const auto &x = a.side->sums, &y = b.side->sums;
    if (k == 3) {
        if (!parity) {
            for (int r : a.triples)
                if (t.fits(r, x[1], y[2]))
                    return true;
        } else {
            for (int r : b.triples)
                if (t.fits(r, x[2], y[1]))
                    return true;
        }
    } else if (!parity) {
        for (int v : a.pairs) {
            int r = v ^ y[2][0];
            if (t.fits(r, x[4]) && t.fits(r, y[4]) && t.fits(r, x[2], y[2]))
                return true;
        }
    } else {
        // Both cliques contain zero.
        for (int r : a.triples)
            if (t.fits(r, x[3], y[1]) && t.fits(r, x[1], y[3]))
                return true;
    }
    return false;
}
bool compatible(const Side &a, const Side &b) {
    for (int x : a.sums[2])
        for (int y : b.sums[2])
            if (integral.d[x ^ y] < 32)
                return false;
    return true;
}
long long solve(const Profile &h, int k, int n) {
    Allowed p(h, 0, k), q(h, 1, k);
    int cnt[2] = {};
    for (int j = 0; j <= k; j++)
        cnt[j & 1] += choose[n][k - j] * choose[12 - n][j];
    int mult = k < 4 ? 1 : 3;
    if (int(p.support.size()) * mult < cnt[0] || int(q.support.size()) * mult < cnt[1])
        return 0;
    vector<Choice> options[2];
    for (int i = 0; i < 2; i++) {
        const auto &two = (k == 3 && i == 0) ? q : p;
        const auto &three = (k == 3 && i == 0) ? p : q;
        for (const Side &a : sides[i ? 12 - n : n]) {
            auto t = three.possible(a.sums[3]);
            if (t.empty())
                continue;
            auto r = two.possible(a.sums[2]);
            if (r.empty())
                continue;
            options[i].push_back({&a, move(r), move(t)});
        }
        if (options[i].empty())
            return 0;
    }
    long long count = 0;
    for (auto &a : options[0])
        for (auto &b : options[1]) {
            if (!compatible(*a.side, *b.side))
                continue;
            count++;
            check(!(passes(k, 0, p, a, b) && passes(k, 1, q, a, b)), "surviving pair");
        }
    return count;
}
// At gap two, the next distance shell also matters. All four-subsets
// occur by negating one of their four unit vectors. A doubled unit
// vector has the same vertical norm and no horizontal label.
void second_shell() {
    int reused = 0;
    for (const Profile &h : active[2]) {
        bool reuse = true;
        for (const auto &t : h.h)
            for (int v : t.d) {
                check(v <= 48, "gap two has a deeper profile");
                if (v > 32 && v < 43)
                    reuse = false;
            }
        if (reuse) {
            // A solution on the second shell would also pass the gap-four test.
            ++reused;
            continue;
        }
        // Restrict to six coordinates with the same coefficient of R.
        const Table &p = h.h[0];
        List support;
        for (int s = 0; s < M; s++)
            if (p.d[s] >= 48)
                support.push_back(s);
        for (auto &c : sides[6]) {
            for (int a : support) {
                int r = a ^ c.sums[2][0];
                if (p.d[r] <= 32)
                    continue;
                bool ok = true;
                for (int v : c.sums[2])
                    if (p.d[r ^ v] < 48) {
                        ok = false;
                        break;
                    }
                if (!ok)
                    continue;
                for (int v : c.sums[4])
                    if (p.d[r ^ v] <= 32) {
                        ok = false;
                        break;
                    }
                check(!ok, "gap two, six-coordinate test");
            }
        }
    }
    cout << "Gap 2 profiles " << active[2].size() << ", reduced to gap 4 " << reused
         << ", eliminated on six coordinates " << active[2].size() - reused << endl;
}

void finish() {
    for (auto &v : sides)
        v.clear();
    List c{0}, u;
    for (int i = 0; i < M; i++) {
        check(integral.d[i] % 16 == 0, "integral parity");
        if (integral.d[i] >= 48)
            u.push_back(i);
    }
    expand(c, u);
    cout << "Translated clique counts for sizes 4 through 8";
    for (int i = 4; i <= 8; i++)
        cout << " " << sides[i].size();
    cout << endl;
    second_shell();
    for (int k : {3, 4}) {
        long long total = 0;
#pragma omp parallel for reduction(+ : total) schedule(dynamic)
        for (int i = 0; i < 3 * int(active[k].size()); i++)
            total += solve(active[k][i / 3], k, i % 3 + 6);
        cout << "Gap " << k << ", mixed pair tests " << total << ", survivors 0" << endl;
    }
}
int main() {
    tables();
    symmetries();
    List G(504);
    iota(G.begin(), G.end(), 0);
    for (int m = 0; m < 16; m++)
        visit(0, m, {}, G);
    check(reps.size() == 2737881 && reps[0] == Mask{}, "mask enumeration");
    cout << reps.size() << " patterns per model" << endl;
    for (int which : {0, 1}) {
        scan(which);
        finish();
    }
    cout << "Completed both searches" << endl;
}
