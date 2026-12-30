#include "spectral.hpp"
// Bound how many individual labels have to be removed from S to permit
// extra labels. All arithmetic here is integral, with upward rounding.
constexpr int H = 1024, scale = 1000000, max_m = 320;
alignas(64) uint16_t weight[96][96 * H];
int bad[128 * H], n[96];
void check(bool both, int threshold, int expected) {
    vector<int> types;
    for (int i = 1; i < 96; i++)
        if (both || !(i & 32))
            types.push_back(i);
    vector<int> large[96];
#pragma omp parallel for
    for (int i : types) {
        int x = i * H;
        vector<int> h;
        for (int a = 0; a < H; a++)
            if (bad[x + a])
                h.push_back(a);
        assert(n[i] == (int)h.size() && n[i] >= 16);
        for (int j : types)
            for (int y = j * H; y < (j + 1) * H; y++)
                if (!bad[x ^ y] || x == y) {
                    int t = 0;
                    for (auto a : h)
                        t += bad[y ^ a];
                    int den = n[i] * n[j];
                    int s = (scale * t + den - 1) / den;
                    assert(s <= 65535);
                    weight[i][y] = s;
                    if (s * 2 > threshold && y != x)
                        large[i].push_back(y);
                }
    }
    int top[96][max_m + 1] = {};
#pragma omp parallel for schedule(dynamic)
    for (int i : types) {
        int x = i * H;
        vector<z> ub;
        for (int j : types) {
            int base = j * H;
            for (int b = 0; b < H; b++) {
                int y = base + b;
                if (bad[x ^ y])
                    continue;
                z q = weight[i][x] + weight[j][base] + 2 * weight[i][y];
                // The positive part is zero unless at least one summand exceeds T/2.
                // Use disjoint passes over these two sets, translating y by b.
                for (int a : large[i]) {
                    if (a != y && !bad[y ^ a])
                        q += max(0, weight[i][a] + weight[j][a ^ b] - threshold);
                }
                for (int a : large[j]) {
                    int s = weight[i][a ^ b];
                    if (s * 2 <= threshold && !bad[x ^ a ^ b])
                        q += max(0, weight[j][a] + s - threshold);
                }
                ub.push_back(q);
            }
        }
        assert(ub.size() >= max_m - 1);
        partial_sort(ub.begin(), ub.begin() + max_m - 1, ub.end(), greater<z>());
        z sum = 0;
        for (int m = 2; m <= max_m; m++) {
            sum += ub[m - 2];
            z cap = (sum + m - 2) / (m - 1) + (m - 2) * threshold;
            assert(cap < 1u << 30);
            top[i][m] = cap;
        }
    }
    cout << (both ? "W" : "U") << " threshold " << threshold;
    for (int extra : {1, 11, 64}) {
        int d = 1;
        for (;; d++) {
            int m = d + extra;
            assert(m <= max_m && 1024 - d > 731);
            int peak = 0;
            for (int i : types)
                peak = max(peak, top[i][m]);
            if (1ll * peak * d >= 2ll * scale * m)
                break;
        }
        cout << ", M=" << 1024 + extra << " needs at least " << d << " removals";
        if (extra == 11)
            assert(d == expected);
    }
    cout << endl;
}
int main() {
    prepare();
    for (int x = 0; x < 128 * H; x++)
        bad[x] = (F[x] > 0);
    for (int i = 1; i < 96; i++)
        n[i] = accumulate(bad + i * H, bad + (i + 1) * H, 0);
    for (int i = 1; i < 64; i++)
        assert(bad[i * H]);
    check(false, 7400, 225);
    check(true, 7960, 216);
}
