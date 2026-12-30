#include "spectral.hpp"
// Indices have the form (a,r,t,b), lengths (10,5,2,10).
// In each fixed (r,t,b) outside S, bound sizes of q=1 flats in the safe set.
struct Failure {
    uint16_t a[1024];
    int n;
};
Failure failed[1 << 17];
void slice_bounds() {
    int peak7 = 0, peak6 = 0, peak_old = 0;
#pragma omp parallel for reduction(max : peak7, peak6, peak_old)
    for (int y = 0; y < 1 << 17; y++) {
        int b = y >> 7;
        int row[1024], ok = 0;
        auto &bad = failed[y];
        for (int a = 0; a < 1024; a++) {
            int key = (y << 10) ^ a;
            if (!quadratic(key) && F[key] != -41)
                bad.a[bad.n++] = a;
            row[a] = int(F[key] == -297);
            ok += F[key] < 0;
        }
        if (y >= 96)
            peak_old = max(peak_old, ok);
        if (y < 96)
            continue;
        walsh(row, 1024);
        for (int i = 1; i < 1024; i++)
            row[i] = abs(row[i]);
        int end = b ? 16 : 8;
        nth_element(row + 1, row + end, row + 1024, greater<int>());
        if (b)
            peak6 = max(peak6, accumulate(row, row + end, 0));
        else
            peak7 = max(peak7, accumulate(row, row + end, 0));
    }
    assert(peak7 == 760 && peak6 == 960 && peak_old == 731);
    cout << "Walsh numerators (denominators 8 and 16) " << peak7 << " " << peak6
         << ", max compatible old labels outside two branches " << peak_old << endl;
}

using Mat = array<int, 4>;
vector<Mat> mats;
template <int D> void enumerate(int r, int start, Mat rows, int pk) {
    if (r == D) {
        mats.push_back(rows);
        return;
    }
    // Each row has a fresh leading bit and arbitrary lower nonpivot bits.
    for (int j = start; j <= 10 - (D - r); j++) {
        int mask = (1 << j) - 1 - pk;
        for (int m = mask;; m = (m - 1) & mask) {
            rows[r] = (1 << j) + m;
            enumerate<D>(r + 1, j + 1, rows, pk | (1 << j));
            if (!m)
                break;
        }
    }
}
template <int D> struct Work {
    static constexpr int L = 1 << D;
    static constexpr int capacity = L * (D == 4 ? 64 : 128 * L);
    int idx[1024], b[L], n;
    int cells[capacity];
    uint8_t usable[L * L * 128] = {};
    int chosen[4][8], lengths[4];
    int lift(int v) { return (b[v / (128 * L)] << 17) ^ ((v / L % 128) << 10); }
    // Partition all candidate cosets into three groups, each containing
    // representatives of the member cosets whose differences are all short.
    bool cover(int pos) {
        if (pos == n)
            return true;
        int cell = cells[pos];
        for (int j = 1; j < L; j++) {
            // Work relative to the reference cell j, an arbitrary point of which
            // is the origin of this group's coordinate system.
            for (int a = 0; a < 1024; a++)
                if (idx[a] == ((cell % L) ^ j)) {
                    int x = lift(cell) ^ a;
                    if (F[x] < 0)
                        continue;
                    int k = 0;
                    for (; k < lengths[j]; k++)
                        if (F[chosen[j][k] ^ x] < 0)
                            break;
                    if (k != lengths[j])
                        continue;
                    chosen[j][lengths[j]++] = x;
                    if (cover(pos + 1))
                        return true;
                    lengths[j]--;
                }
        }
        return false;
    }
    // Translate one whole coset to zero. A larger packing requires
    // L additional mutually compatible cosets.
    bool clique(int need, const int *c, int size) {
        if (need == 1)
            return size > 0;
        int next[capacity];
        for (int i = 0; i + need <= size; i++) {
            int m = 0, v = c[i];
            for (int j = i + 1; j < size; j++) {
                next[m] = c[j];
                m += usable[v ^ c[j]];
            }
            if (m >= need - 1 && clique(need - 1, next, m))
                return true;
        }
        return false;
    }
    int test(const Mat &M) {
        b[0] = 0;
        for (int i = 1; i < L; i++)
            b[i] = b[i & (i - 1)] ^ M[ct(i)];
        idx[0] = 0;
        for (int i = 0; i < 10; i++) {
            int k = 0;
            for (int j = 0; j < D; j++)
                k |= ((M[j] >> i) & 1) << j;
            for (int t = 0; t < (1 << i); t++)
                idx[t + (1 << i)] = idx[t] ^ k;
        }
        n = 0;
        for (int j = 0; j < (D == 4 ? 1 : L); j++) {
            int m[2] = {0, 0};
            for (int w = 0; w < L; w++)
                m[parity(j & w)] |= 1u << w;
            for (int r = 0; r < 128; r++) {
                // At rank six the exhaustive run covers U only.
                if (D == 4 && (r & 32))
                    continue;
                int offset = (j * 128 + r) * L;
                int a = m[r >= 96];
                if (!a)
                    continue;
                auto &f = failed[b[j] * 128 + r];
                for (int k = 0; k < f.n && a; k++)
                    a &= ~(1u << idx[f.a[k]]);
                while (a) {
                    int val = offset ^ ct(a);
                    usable[val] = 1;
                    cells[n++] = val;
                    a &= a - 1;
                }
            }
        }
        assert(n >= L - 1 && n <= capacity);
        for (int i = 0; i < L - 1; i++)
            assert(cells[i] == i + 1);
        if constexpr (D == 2) {
            assert(n <= 9);
            fill(lengths, lengths + 4, 0);
            assert(cover(3));
        } else if (n >= L) {
            reverse(cells, cells + n);
            assert(!clique(L, cells, n));
        }
        for (int i = 0; i < n; i++)
            usable[cells[i]] = 0;
        return n - (L - 1);
    }
};
template <int D> void run(int expected) {
    mats.clear();
    enumerate<D>(0, 0, {}, 0);
    int n = mats.size();
    assert(n == expected);
    int peak = 0;
    long long total = 0;
#pragma omp parallel reduction(max : peak) reduction(+ : total)
    {
        Work<D> w;
#pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < n; i++) {
            int a = w.test(mats[i]);
            peak = max(peak, a);
            total += a;
        }
    }
    cout << "Rank " << 10 - D << ", checked " << n << ", maximum extra cells " << peak
         << ", total extras " << total << ", limit 1024" << endl;
}
int main() {
    prepare();
    slice_bounds();
    run<2>(174251);
    run<3>(6347715);
    run<4>(53743987);
}
