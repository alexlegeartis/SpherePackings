// Integer verifier for 34 + 5 dimensions. No precomputed input tables.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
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
constexpr int factor[][7] = {{2, -1, -1, 0, -1, 0, 0}, {0, 3, -1, 0, -1, 0, 0},
                             {0, 0, 4, -3, -2, 0, 0},  {0, 0, 0, 5, -2, 0, 0},
                             {0, 0, 0, 0, 4, -5, 0},   {0, 0, 0, 0, 0, 3, -4},
                             {0, 0, 0, 0, 0, 0, 1}};
constexpr int weight[] = {30, 10, 5, 3, 3, 5, 40};
int minimum[2][16384], coordinates[7];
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
// y=2x for even masks, y=4x for odd ones. 60 G = factor^t diag(weight) factor.
void local(int i, int norm, int odd) {
    if (i < 0) {
        int key = 0;
        for (int j = 0; j < 7; j++) {
            int u = coordinates[j] - (odd * ((82 >> j) & 1));
            key |= ((u / (odd + 1)) & 3) << (2 * j);
        }
        check(norm % (60 * (1 + odd)) == 0, "residue denominator");
        auto &z = minimum[odd][key];
        z = min(z, norm / (60 * (1 + odd)));
        return;
    }
    int b = 0;
    for (int k = i + 1; k < 7; k++)
        b += factor[i][k] * coordinates[k];
    int cap = 60 * (odd ? 112 : 24);
    // Every admissible y_i lies on one of the two monotone rays.
    int start = (-b) / factor[i][i];
    for (int dir : {1, -1}) {
        for (int a = start - (dir < 0);; a += dir) {
            int r = factor[i][i] * a + b;
            int t = norm + weight[i] * r * r;
            if (t > cap && a != start)
                break;
            if (t > cap || (odd && ((a ^ (82 >> i)) & 1)))
                continue;
            coordinates[i] = a;
            local(i - 1, t, odd);
        }
    }
}
void tables() {
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) {
            int x = 0;
            for (int k = 0; k < 7; k++)
                x += weight[k] * factor[k][i] * factor[k][j];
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
    set<array<Map, 2>> unique(actions.begin(), actions.end());
    check(unique.size() == 504, "distinct actions");
    for (auto &a : actions) {
        array<Map, 2> inverse{};
        for (int t = 0; t < 2; t++)
            for (int x = 0; x < 64; x++)
                inverse[t][a[t][x]] = x;
        check(unique.count(inverse), "inverse action");
    }
}
vector<Mask> representatives;
void visit(int i, int flags, Mask m, const List &fixing) {
    if (i == 4) {
        representatives.push_back(m);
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
// Six coordinates in quarter units. The last coordinate also carries
// the parity of the sum of the removed integer parts.
int inv[128];

using Row = array<int, 64>;
using Demands = array<Row, 2>;
int loc[8192][2][64];
map<Demands, vector<int>> prof;
int coordinate(int q, int j) { return ((q >> (2 * j)) & 3) + (j == 5 ? (q >> 12) * 4 : 0); }
void prepare() {
    for (int q = 0; q < 8192; q++) {
        Demands p;
        for (int b = 0; b < 2; b++) {
            for (int t = 0; t < 64; t++) {
                int sum = 0, s = 0, pen = 100;
                for (int j = 0; j < 6; j++) {
                    int c = coordinate(q, j) + b * 2;
                    int u = (j == 5 ? __builtin_parity(t & 31) : (t >> j & 1));
                    if (c - 4 * u > 4)
                        u += 2;
                    int y = abs(c - 4 * u);
                    check(y <= 4, "D6 coords");
                    s += y * y;
                    sum += u;
                    pen = min(pen, 64 - 16 * y);
                }
                loc[q][b][t] = s + ((((sum >> 1) ^ (t >> 5)) & 1) ? pen : 0);
                p[b][t] = max(0, (103 - loc[q][b][t]) / 2);
            }
            sort(p[b].rbegin(), p[b].rend());
        }
        prof[p].push_back(q);
    }
    cout << "number of profiles " << prof.size() << endl;
}
bool allow(int counts[2][242], Demands const &p) {
    for (int b = 0; b < 2; b++)
        for (int j = 0; j < 64; j++)
            if (counts[b][p[b][j]] <= j)
                return false;
    return true;
}
// In one bank all 64 costs must fit in a translate of L_23.
// Bucket 55 is enough because the highest demand is 51.
bool lines(const Table *arm, Demands const &p) {
    for (int b = 0; b < 2; b++) {
        int count[64][56] = {};
        for (int i = 0; i < M; i++) {
            int x = min(55, int(arm[b].d[i]));
            count[((i >> 6) & 63) ^ gf(i & 63, 23)][x]++;
        }
        bool ok = false;
        for (auto &a : count) {
            int k = 0;
            for (int h = 55; h >= 0; h--) {
                if (k < 64 && p[b][k] > h)
                    break;
                k += a[h];
                if (k >= 64) {
                    ok = true;
                    break;
                }
            }
            if (ok)
                break;
        }
        if (!ok)
            return false;
    }
    return true;
}

// First apply only tests invariant under the simultaneous maps.
// Restore every surviving mask before using the actual 64 local labels.
vector<Mask> sieve(int flags, const vector<Table> &pairs) {
    List all(504);
    iota(all.begin(), all.end(), 0);
    representatives.clear();
    visit(0, flags, Mask{}, all);
    vector<Mask> survivors;
#pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < int(representatives.size()); i++) {
        auto m = representatives[i];
        int anchor = 1;
        while (anchor < 4 && m[anchor] >= 128)
            anchor++;
        if (anchor < 4 && (m[anchor] & 2))
            continue;
        int counts[2][242] = {};
        Table arm[2];
        for (int j = 0; j < 2; j++) {
            Table t;
            const auto &p = pairs[128 * (m[0] & 127) + (m[1] & 127)];
            extend(p.d, t.d, 2, m[2]);
            extend(t.d, arm[j].d, 3, m[3]);
            for (int x : arm[j].d)
                counts[j][x]++;
            for (int l = 240; l >= 0; l--)
                counts[j][l] += counts[j][l + 1];
            if (!j)
                for (int r = 1; r < 4; r++)
                    m[r] ^= 82;
        }
        for (const auto &item : as_const(prof))
            if (allow(counts, item.first) && lines(arm, item.first)) {
#pragma omp critical
                survivors.push_back(representatives[i]);
                break;
            }
    }
    cout << "Quarter flags " << flags << ", representatives " << representatives.size()
         << ", surviving " << survivors.size() << endl;
    set<Mask> expanded;
    for (auto raw : survivors) {
        for (const auto &A : actions) {
            for (int e = 0; e < 16; e++)
                if ((e & flags) == e) {
                    Mask m{};
                    for (int j = 0; j < 4; j++) {
                        int t = inv[raw[j] & 127], odd = (flags >> j) & 1;
                        int z = A[odd][t & 63],
                            r = odd ? ((e >> j) & 1) : ((w[0][t] / 16 ^ w[0][z] / 16) & 1);
                        m[j] = 128 * odd + phase[z + 64 * r];
                    }
                    if (m[1] & 2)
                        for (int j = 1; j < 4; j++)
                            m[j] ^= 82;
                    expanded.insert(m);
                }
        }
    }
    return vector<Mask>(expanded.begin(), expanded.end());
}
using Point = array<int, 6>;
int f[64];
using Step = array<int, 3>;
Step steps[8192][128];
void shifts() {
    for (int i = 0; i < 128; i++)
        inv[phase[i]] = i;
    int B[6] = {88, 4613, 5130, 6396, 7485, 5014};
    for (int i = 1; i < 64; i++)
        f[i] = f[i & (i - 1)] ^ B[__builtin_ctz(i)];
    set<int> labels;
    for (int x : f) {
        check(((x >> 6) & 63) == gf(x & 63, 23), "offset line");
        labels.insert(x);
    }
    check(labels.size() == 64 && f[63] == 4096, "f");
    for (int q = 0; q < 8192; q++) {
        for (int b = 0; b < 2; b++)
            for (int i = 0; i < 64; i++)
                steps[q][64 * b + i] = {loc[q][b][i], b, f[i]};
        sort(steps[q], steps[q] + 128);
    }
}

struct Block {
    Table arm[2];
    void build(Mask base, const vector<Table> &pairs) {
        int offset = 2212;
        for (int j = 1; j < 4; j++)
            offset ^= tag[j][inv[82 & ~base[j]]];
        for (int b = 0; b < 2; b++) {
            Mask m = base;
            if (b)
                for (int j = 1; j < 4; j++)
                    m[j] ^= 82;
            Table t, y;
            extend(pairs[128 * (m[0] & 127) + (m[1] & 127)].d, t.d, 2, m[2]);
            extend(t.d, y.d, 3, m[3]);
            for (int j = 0; j < M; j++)
                arm[b].d[j] = y.d[j ^ (b ? offset : 0)];
        }
    }
    int height(int q, int u, int bound = 0) const {
        int best = 1000;
        for (auto [d, b, x] : steps[q]) {
            if (d >= best || best < bound)
                break;
            best = min(best, d + 2 * arm[b].d[u ^ x]);
        }
        return best;
    }
};
vector<Point> deepest(const vector<Table> &pairs, int flags, vector<Point> &wide) {
    auto batch = sieve(flags, pairs);
    vector<Point> deep;
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < int(batch.size()); i++) {
        auto m = batch[i];
        Block block;
        block.build(m, pairs);
        int counts[2][242] = {};
        for (int b = 0; b < 2; b++) {
            for (int x : block.arm[b].d)
                counts[b][x]++;
            for (int h = 240; h >= 0; h--)
                counts[b][h] += counts[b][h + 1];
        }
        for (const auto &item : prof)
            if (allow(counts, item.first) && lines(block.arm, item.first)) {
                for (int q : item.second) {
                    auto [d, b, x] = steps[q][0];
                    for (int j = 0; j < M; j++)
                        if (2 * block.arm[b].d[j] + d >= 102) {
                            int u = x ^ j;
                            int z = block.height(q, u, 102);
                            if (z >= 102) {
                                Point p{m[0], m[1], m[2], m[3], q, u};
#pragma omp critical
                                wide.push_back(p);
                            }
                            if (z >= 104) {
                                check(z == 104, "maximum depth");
#pragma omp critical
                                deep.push_back({m[0], m[1], m[2], m[3], q, u});
                            }
                        }
                }
            }
    }
    sort(deep.begin(), deep.end());
    if (batch.size())
        cout << "Expanded " << batch.size() << ", deep " << deep.size() << endl;
    return deep;
}

// The subtrahend has zero quarter flags in all calls. A horizontal carry
// goes to the syndrome, a six-coordinate carry goes through f.
Point sub(Point a, Point b) {
    int u = a[5] ^ b[5];
    Point c{};
    for (int i = 0; i < 4; i++) {
        c[i] = a[i] ^ b[i];
        u ^= tag[i][inv[b[i] & ~a[i]]];
    }
    int sum = 0, t = 0;
    for (int j = 0; j < 6; j++) {
        int y = coordinate(a[4], j) - coordinate(b[4], j);
        int r = y & 3, k = (y - r) / 4;
        c[4] |= r << (2 * j);
        sum += k;
        if (j < 5)
            t |= (k & 1) << j;
    }
    c[4] |= (sum & 1) << 12;
    sum -= sum & 1;
    c[5] = u ^ f[t | (((sum / 2) & 1) << 5)];
    return c;
}

// If four labels are pairwise at depth at least 102/16, two have the
// same quarter flags. Translate those two to zero and a half-mask label.
// The other two would have to be adjacent common neighbors of that pair.
void check_d5(vector<Point> const &wide) {
    check(wide.size() == 6848, "wide shifts");
    set<Point> S(wide.begin(), wide.end());
    check(S.size() == wide.size(), "distinct shifts");
    vector<Point> base;
    for (auto a : wide) {
        int flag = a[0] >> 7;
        for (int k = 1; k < 4; k++)
            check((a[k] >> 7) == flag, "quarter flags");
        if (!flag)
            base.push_back(a);
    }
    check(base.size() == 4320, "zero flags");
    int triples = 0;
    for (auto x : base) {
        vector<Point> common;
        for (auto y : wide)
            if (S.count(sub(y, x))) {
                check(y[0] < 128, "mixed triangle");
                for (auto z : common)
                    check(!S.count(sub(y, z)), "four labels at depth 102/16");
                common.push_back(y);
            }
        triples += common.size();
    }
    check(triples == 384, "wide triples");
    cout << "At depth >= 102/16: " << wide.size() << " labels, " << triples / 2
         << " triangles through zero, no four-clique\n";
}

bool rook(int a, int b, int n, const vector<Byte> &mat, const vector<Byte> &g,
          const vector<vector<int>> &adj) {
    int h[9] = {b};
    // relative to the centre a, the nine adjacent triples form a 3x3 grid.
    // Numbering: 0 1 2 / 3 5 6 / 4 7 8.
    constexpr int src[] = {0, 0, 0, 0, 0, 1, 2, 1, 2};
    constexpr int tar[] = {0, 1, 2, 3, 6, 4, 5, 7, 8};
    auto extend_grid = [&](auto &go, int k) -> bool {
        if (k == 9)
            return true;
        for (int x : adj[a]) {
            if (!g[x * n + h[src[k]]])
                continue;
            if (k == 2 && x < h[1])
                continue;
            if (k == 3 && x < h[1])
                continue;
            if (k == 4 && x < h[3])
                continue;
            bool ok = true;
            for (int l = 0; l < k; l++) {
                bool nn = (tar[k] / 3 == tar[l] / 3 || tar[k] % 3 == tar[l] % 3);
                if (nn ? !g[x * n + h[l]] : mat[x * n + h[l]] < 32) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                h[k] = x;
                if (go(go, k + 1))
                    return true;
            }
        }
        return false;
    };
    return extend_grid(extend_grid, 1);
}

void scan() {
    constexpr int sl[4] = {1, 14, 15, 22};
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < 128; i++)
            tag[j][i] = (i & 63) + 64 * gf(sl[j], i & 63) + 4096 * (i >> 6);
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
    symmetries();
    check(prof.size() == 43, "local profiles");
    vector<Point> deep, wide;
    vector<Table> pairs(128 * 128);
    for (int type : {3, 2, 1, 0}) {

        for (int i = 0; i < 128; i++)
            for (int j = 0; j < 128; j++) {
                auto h = pairs[128 * i + j].d;
                fill_n(h, M, Byte(240));
                for (int a = 0; a < 128; a++)
                    for (int b = 0; b < 128; b++) {
                        int s = tag[0][a] ^ tag[1][b];
                        h[s] = min<int>(h[s], w[i + 128 * (type & 1)][a] +
                                                  w[j + 64 * (type & 2)][b]);
                    }
            }

        for (int flags = type; flags < 16; flags += 4) {
            auto add = deepest(pairs, flags, wide);
            deep.insert(deep.end(), add.begin(), add.end());
        }
    }
    check_d5(wide);
    int even = 0;
    for (auto p : deep) {
        check((p[4] & 1365) == 0, "all D6 components half-integral");
        even++;
    }
    cout << "Total " << deep.size() << ", half " << even << endl;
    // Verify the two banks of the 34-dimensional lattice, including the zero phase.
    Block zero;
    zero.build(Mask{}, pairs);
    for (int b = 0; b < 2; b++)
        for (int t = 0; t < 64; t++)
            if (b || t)
                check(loc[0][b][t] + 2 * zero.arm[b].d[f[t]] >= 128, "34D minimum");
    for (auto p : deep)
        check(*max_element(p.begin(), p.begin() + 4) < 128, "half masks only");
    check(deep.size() == 3936, "number of deep shifts");
    check(is_sorted(deep.begin(), deep.end()), "canonical order");
    int n = deep.size();
    vector<Byte> mat(n * n);
    {
        map<Mask, int> mm;
        vector<Mask> diff;
        for (int i = 0; i < n; i++)
            for (int j = 0; j <= i; j++) {
                Mask m;
                for (int u = 0; u < 4; u++)
                    m[u] = deep[i][u] ^ deep[j][u];
                if (!mm.count(m)) {
                    mm[m] = diff.size();
                    diff.push_back(m);
                }
            }
        cout << diff.size() << " diff masks" << endl;
        vector<Block> data(diff.size());
#pragma omp parallel for
        for (int i = 0; i < int(diff.size()); i++)
            data[i].build(diff[i], pairs);
#pragma omp parallel for
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                auto p = sub(deep[i], deep[j]);
                Mask key{p[0], p[1], p[2], p[3]};
                int value = data[as_const(mm).at(key)].height(p[4], p[5]);
                check(!(value & 1), "difference units");
                mat[i * n + j] = value / 2;
            }
    }
    int triangles = 0;
    for (int i = 0; i < n; i++) {
        int partners = 0;
        for (int j = 0; j < n; j++) {
            int h = mat[i * n + j];
            check(h == mat[j * n + i] && ((i == j) == (h == 0)) && h <= 52,
                  "difference table");
            if (h > 48)
                partners++;
        }
        check(partners <= 2, "a D5 root clique is impossible");
        triangles += partners;
    }
    check(triangles == 192, "triangle count");
    cout << "Deep triangles containing zero " << triangles / 2
         << ", no clique of size five\n";
    vector<Byte> g(n * n);

    // Each item is a directed edge of the graph of eligible neighbors.
    map<Point, vector<int>> diff;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (mat[i * n + j] >= 48) {
                diff[sub(deep[i], deep[j])].push_back(i * n + j);
                g[i * n + j] = 1;
            }
    vector<vector<int>> E;
    for (auto &z : diff)
        if (z.second.size() >= 5)
            E.push_back(z.second);

    // A is a relation on pairs of neighbors; B links a neighbor with a root.
    auto A = g, B = g;
    for (int round = 0; round < 12; round++) {
        // Test B against all possible octahedra for each fixed root label.
        vector<Byte> L(n * n);
#pragma omp parallel for schedule(dynamic)
        for (int l = 0; l < int(E.size()); l++) {
            auto &list = E[l];
            vector<int> F;
            for (int e : list)
                if (B[e])
                    F.push_back(e);
            if (F.size() < 6)
                continue;
            int m = F.size();
            vector<Byte> R(m * m);
            vector<vector<int>> N(m);
            for (int i = 0; i < m; i++)
                for (int j = i + 1; j < m; j++) {
                    int z = F[i] / n * n + F[j] / n;
                    if (A[z]) {
                        R[i * m + j] = R[j * m + i] = 2;
                        N[i].push_back(j);
                        N[j].push_back(i);
                    } else if (mat[z] >= 32)
                        R[i * m + j] = R[j * m + i] = 1;
                }
            for (int i = 0; i < m; i++)
                if (!L[F[i]] && N[i].size() >= 4) {
                    for (int j = 0; j < m && !L[F[i]]; j++)
                        if (i != j && R[i * m + j] && N[j].size() >= 4) {
                            vector<int> both;
                            for (int k : N[i])
                                if (R[j * m + k] == 2)
                                    both.push_back(k);
                            if (both.size() < 4)
                                continue;
                            for (int k : both) {
                                for (int h : both)
                                    if (h > k && R[k * m + h]) {
                                        for (int r : both)
                                            if (R[k * m + r] == 2 && R[h * m + r] == 2) {
                                                for (int t : both)
                                                    if (t > r && R[r * m + t] &&
                                                        R[k * m + t] == 2 &&
                                                        R[h * m + t] == 2) {
                                                        L[F[i]] = L[F[j]] = 1;
                                                        break;
                                                    }
                                                if (L[F[i]])
                                                    break;
                                            }
                                        if (L[F[i]])
                                            break;
                                    }
                                if (L[F[i]])
                                    break;
                            }
                        }
                }
        }
        auto count = [](const vector<Byte> &v) { return accumulate(v.begin(), v.end(), 0); };
        cout << "round " << round << " A " << count(A) << " B " << count(B) << " oct "
             << count(L) << flush;
        auto filter = [&](vector<Byte> &V, const vector<Byte> &R, bool sym) {
            vector<vector<int>> adj(n);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    if (V[i * n + j])
                        adj[i].push_back(j);
            vector<Byte> W(n * n);
#pragma omp parallel for schedule(dynamic)
            for (int i = 0; i < n; i++)
                if (adj[i].size() >= 9)
                    for (int j : adj[i])
                        W[i * n + j] = rook(i, j, n, mat, R, adj);
            for (int i = 0; i < n; i++)
                for (int j : adj[i])
                    V[i * n + j] = W[i * n + j] && (!sym || W[j * n + i]);
        };
        filter(L, g, false);
        cout << " rook " << count(L) << flush;
        // Each A edge needs a square of four common roots.
        vector<Byte> U(n * n);
#pragma omp parallel for schedule(dynamic)
        for (int l = 0; l < int(E.size()); l++) {
            auto &F = E[l];
            for (int e : F)
                if (A[e]) {
                    int a = e / n, b = e % n;
                    vector<int> both;
                    for (int z : F)
                        if (L[a * n + z / n] && L[b * n + z % n])
                            both.push_back(z / n);
                    if (both.size() < 4)
                        continue;
                    for (int k : both) {
                        for (int h : both)
                            if (h > k && mat[k * n + h] >= 32) {
                                for (int r : both)
                                    if (g[k * n + r] && g[h * n + r]) {
                                        for (int t : both)
                                            if (t > r && mat[r * n + t] >= 32 &&
                                                g[k * n + t] && g[h * n + t]) {
                                                U[e] = 1;
                                                break;
                                            }
                                        if (U[e])
                                            break;
                                    }
                                if (U[e])
                                    break;
                            }
                        if (U[e])
                            break;
                    }
                }
        }
        cout << " square " << count(U) << flush;
        filter(U, U, true);
        cout << " star " << count(U) << endl;
        if (U == A && L == B)
            break;
        A.swap(U);
        B.swap(L);
        if (!count(A) || !count(B))
            break;
    }

    check(A == B && accumulate(A.begin(), A.end(), 0) == 4624, "local relations");
    // Every one of the 20 neighbors lies in the same component of A.
    vector<int> seen(n);
    int live = 0, components = 0;
    for (int u = 0; u < n; u++)
        if (!seen[u]) {
            vector<int> comp{u};
            seen[u] = 1;
            for (size_t h = 0; h < comp.size(); h++)
                for (int j = 0; j < n; j++)
                    if (!seen[j] && A[n * comp[h] + j]) {
                        seen[j] = 1;
                        comp.push_back(j);
                    }
            if (comp.size() < 20)
                continue;
            live += comp.size();
            components++;
            // For fixed i, all possible normal-root labels through i are i-j.
            map<Point, int> ids;
            for (int i : comp)
                for (int j = 0; j < n; j++)
                    if (B[i * n + j])
                        ids.emplace(sub(deep[i], deep[j]), 0);
            int m = 0;
            for (auto &item : ids)
                item.second = m++;
            vector<vector<int>> count(m, vector<int>(m));
            for (int i : comp) {
                vector<pair<int, int>> reps;
                for (int j = 0; j < n; j++)
                    if (B[i * n + j])
                        reps.push_back({j, ids.at(sub(deep[i], deep[j]))});
                for (auto [j, x] : reps)
                    for (auto [k, y] : reps)
                        if (mat[j * n + k] >= 48)
                            count[x][y]++;
            }
            // The roots e_i-e_0 for 1<=i<=5 all have to fit.
            int edges = 0;
            for (int a = 0; a < m; a++)
                for (int b = a + 1; b < m; b++)
                    edges += count[a][b] >= 3;
            auto clique = [&](auto &self, vector<int> const &U, int needed) -> bool {
                if (!needed)
                    return true;
                for (int a = 0; a + needed <= int(U.size()); a++) {
                    vector<int> V;
                    for (int b = a + 1; b < int(U.size()); b++)
                        if (count[U[a]][U[b]] >= 3)
                            V.push_back(U[b]);
                    if (self(self, V, needed - 1))
                        return true;
                }
                return false;
            };
            vector<int> vertices(m);
            iota(vertices.begin(), vertices.end(), 0);
            check(!clique(clique, vertices, 5), "root configuration not excluded");
            cout << "Component " << comp.size() << ", root labels " << m
                 << ", compatible pairs " << edges << ", no 5-clique\n";
        }
    check(components == 2 && live == 128, "components");
    cout << "Every translate of the 51-site patch has a vacancy.\n";
}
int main() {
    prepare();
    tables();
    shifts();
    scan();
}
