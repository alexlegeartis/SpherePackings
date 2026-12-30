#include "spectral.hpp"
// All 32 label bits in dimension 64. Test any union of five cosets
// of any eight-dimensional direction contained in S.
constexpr int row_count = 1 << 22;
constexpr int width = 1 << 12;
constexpr int quotient = 1 << 16;
struct Row {
    uint16_t n, constant, fail[96];
};
Row rows[row_count];
u ext[32];
int q32(u v) { return parity(v & reverse32(v) & 65535u); }
void setup() {
    vector<u> chars;
    prepare(&chars);
    for (int i = 0; i < 17; i++)
        ext[i] = basis[i];
    for (int i = 0; i < 10; i++)
        ext[22 + i] = basis[17 + i];
    for (int i = 0; i < 5; i++) {
        u v = 1u << (27 + i);
        for (int k = 0; k < 10; k++)
            if (parity(reverse32(basis[k]) & v))
                v ^= ext[22 + k];
        ext[17 + i] = v;
    }
    for (int j = 0; j < 32; j++)
        for (int i = 0; i < 10; i++)
            assert(parity(reverse32(ext[j]) & ext[i]) == int(j == i + 22));
    for (u &v : chars) {
        u key = 0;
        for (int i = 0; i < 32; i++)
            key |= u(parity(v & ext[i])) << i;
        v = key;
    }
    vector<u> shifts(row_count);
    for (int i = 1; i < row_count; i++)
        shifts[i] = shifts[i & (i - 1)] ^ ext[10 + ct(i)];
    z totals[5] = {};
    for (int h = 0; h < 32; h++) {
        fill(F, F + N, 0);
        for (u v : chars)
            F[v & (N - 1)] += parity((v >> 27) & h) ? -1 : 1;
        walsh(F, N);
#pragma omp parallel for reduction(+ : totals[ : 5])
        for (int j = 0; j < (1 << 17); j++) {
            int y = (h << 17) + j;
            auto &r = rows[y];
            r.constant = q32(shifts[y]);
            for (int a = 0; a < 1024; a++) {
                int v = F[(j << 10) + a];
                int q = r.constant ^ parity((y >> 12) & a);
                assert(q == (v == -297 || v == 215));
                if (!q && v != -41) {
                    assert(r.n < 96);
                    r.fail[r.n++] = a;
                }
                if (!a && !y) {
                    assert(v == 75735);
                    continue;
                }
                int c = v == -41 ? 0 : v == -297 ? 1 : v == 215 ? 2 : v == 2007 ? 3 : 4;
                assert(c != 4 || v == 10199);
                totals[c]++;
            }
        }
    }
    cout << "Nonzero 32-bit differences by F (-41,-297,215,2007,10199)";
    for (z count : totals)
        cout << " " << count;
    cout << endl;
    assert(accumulate(totals, totals + 5, z(0)) == 0xffffffffu);
}
struct Work {
    uint8_t idx[1024], ok[quotient] = {};
    int cells[quotient], sol[4];
    bool clique(int need, const int *p, int n) {
        if (need == 0)
            return true;
        int next[quotient];
        for (int i = 0; i + need <= n; i++) {
            int a = p[i], k = 0;
            sol[need - 1] = a;
            for (int j = i + 1; j < n; j++) {
                next[k] = p[j];
                k += ok[a ^ p[j]];
            }
            if (k >= need - 1 && clique(need - 1, next, k))
                return true;
        }
        return false;
    }
    int test(int h0, int h1) {
        int b[4] = {0, h0, h1, h0 ^ h1}, n = 0;
        for (int a = 0; a < 1024; a++)
            idx[a] = parity(h0 & a) + 2 * parity(h1 & a);
        for (int j = 0; j < 4; j++) {
            int mask[2] = {};
            for (int w = 0; w < 4; w++)
                mask[parity(j & w)] |= 1 << w;
            auto *slice = rows + b[j] * width;
            for (int t = 0; t < width; t++) {
                const auto &r = slice[t];
                int m = mask[r.constant];
                for (int k = 0; k < r.n && m; k++)
                    m &= ~(1 << idx[r.fail[k]]);
                for (; m; m &= m - 1) {
                    int v = 4 * (width * j + t) + ct(m);
                    ok[v] = 1;
                    cells[n++] = v;
                }
            }
        }
        assert(n >= 3 && !ok[0]);
        if (clique(4, cells, n)) {
#pragma omp critical
            {
                cout << "WIN " << h0 << " " << h1;
                for (int x : sol)
                    cout << " " << x;
                cout << endl;
            }
            exit(2);
        }
        for (int i = 0; i < n; i++)
            ok[cells[i]] = 0;
        return n;
    }
};
int main() {
    setup();
    vector<array<int, 2>> pairs;
    // The three nonzero words of a plane have a unique increasing order.
    for (int i = 1; i < 1024; i++)
        for (int j = i + 1; j < 1024; j++)
            if (j < (j ^ i))
                pairs.push_back({i, j});
    assert(pairs.size() == 174251);
    int peak = 0;
    z total = 0;
#pragma omp parallel reduction(max : peak) reduction(+ : total)
    {
        Work w;
#pragma omp for schedule(dynamic, 32)
        for (int j = 0; j < int(pairs.size()); j++) {
            int n = w.test(pairs[j][0], pairs[j][1]);
            peak = max(n, peak);
            total += n;
        }
    }
    cout << "64D full 32-bit model, rank 8, checked " << pairs.size() << ", total candidate cosets "
         << total << ", maximum " << peak << ", no 5-coset packing" << endl;
}
