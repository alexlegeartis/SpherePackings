#pragma once
#include "spectral.hpp"
// Separate the bits of the empty subset and the 15 pairs from the
// 11 bits for four-subsets. These groups interleave in the original label.
u low[65536], high[2048], normal[2048], col[64];
u scatter(u v, u mask) {
    u x = 0;
    while (mask) {
        if (v & 1)
            x |= mask & -mask;
        v >>= 1;
        mask &= mask - 1;
    }
    assert(v == 0);
    return x;
}
void coordinates() {
    u small = 0, big = 0;
    for (int k = 0; k < 27; k++) {
        if (pc(evenarr[k]) == 4)
            big |= 1u << k;
        else
            small |= 1u << k;
    }
    assert(pc(small) == 16 && pc(big) == 11);
    for (int i = 0; i < 65536; i++)
        low[i] = from_label(scatter(i, small));
    for (int i = 0; i < 2048; i++)
        high[i] = from_label(normal[i] = scatter(i, big));
    for (u x = 0; x < 64; x++) {
        col[x] = 1 + 2 * x;
        for (u k = 0; k < 15; k++)
            if ((x & pairmask[k]) == pairmask[k])
                col[x] |= 1u << (7 + k);
    }
}

// Binary column reduction. Each solution is a particular sign mask plus
// an arbitrary sum of kernel generators. The remainder indexes the cokernel.
struct Reduction {
    u piv[22] = {}, solution[22] = {}, residue[22] = {}, kernel[32] = {};
    int nullity = 0, columns = 0;
    u apply(u x, const u rows[]) const {
        u a = 0;
        for (; x; x &= x - 1)
            a ^= rows[ct(x)];
        return a;
    }
    u rem(u x) const { return apply(x, residue); }
    u lift(u x) const { return apply(x, solution); }
    void add(u y) {
        u k = 1u << columns++;
        while (y) {
            int j = ct(y);
            if (!piv[j]) {
                piv[j] = y;
                solution[j] = k;
                return;
            }
            k ^= solution[j];
            y ^= piv[j];
        }
        kernel[nullity++] = k;
    }
    void finalize() {
        int n = 0;
        for (int i = 21; i >= 0; i--) {
            if (piv[i]) {
                residue[i] = rem(piv[i] ^ (1u << i));
                solution[i] ^= lift(piv[i] ^ (1u << i));
            } else
                residue[i] = 1 << n++, solution[i] = 0;
        }
        assert(n == 22 - columns + nullity);
    }
};
using Labels = array<uint8_t, 65536>;
void fill_support(const vector<int> &odd, const vector<int> &free_sites, bool cut, Labels &out,
                  int linked = 0) {
    int n = odd.size();
    assert(n == 16 || n == 24 || n == 28);
    int counts[22] = {};
    Reduction a;
    // linked = +1 or -1 prescribes equal or opposite h signs at the first two
    // odd sites. In the 53D check these sites, if linked, are 10 and 11.
    if (cut && odd[0] == 10) {
        assert(odd[1] == 11);
        linked = 1;
    }
    bool merge = linked != 0;
    if (merge) {
        a.add(col[odd[0]] ^ col[odd[1]]);
    }
    for (int j : odd) {
        for (int b = 0; b < 22; b++)
            counts[b] += (col[j] >> b) & 1;
        if (!merge || j > odd[1])
            a.add(col[j]);
    }
    a.finalize();
    u target = 0;
    for (int k = 0; k < 22; k++) {
        assert(!(counts[k] & 1));
        target |= (counts[k] >> 1 & 1) << k;
    }
    if (linked < 0)
        target ^= col[odd[1]];
    // Flag 1 is empty E, 2 is E={10,11} with linked signs.
    // Flag 4 means a choice with at least one independently signed even site.
    vector<uint8_t> options(1u << (22 - a.columns + a.nullity));
    options[0] = 1;
    u both = col[10] ^ col[11];
    if (cut && n + 8 <= 28 && !merge)
        options[a.rem(both)] |= 2;
    for (int x : free_sites)
        if (n + 4 <= 28) {
            options[a.rem(col[x])] |= 4;
            if (cut && n + 12 <= 28 && !merge)
                options[a.rem(col[x] ^ both)] |= 4;
            if (n + 8 <= 28)
                for (int y : free_sites)
                    if (y < x) {
                        options[a.rem(col[x] ^ col[y])] |= 4;
                        if (n + 12 <= 28)
                            for (int site : free_sites)
                                if (site < y)
                                    options[a.rem(col[x] ^ col[y] ^ col[site])] |= 4;
                    }
        }
    for (int j = 0; j < 32768; j++) {
        if (out[2 * j] && out[2 * j + 1])
            continue;
        u goal = target ^ (j << 7);
        int pos = options[a.rem(goal)];
        if (!pos)
            continue;
        // At weight 16, replace one free odd entry h by -3h to toggle bit zero.
        if ((pos & 4) || (n == 16 && (pos & 1))) {
            out[2 * j] = out[2 * j + 1] = 1;
            continue;
        }
        for (int h = 0; h < 2; h++)
            if (pos >> h & 1) {
                u v = a.lift(goal ^ (h ? both : 0));
                for (u k = 0; k < (1u << a.nullity); k++) {
                    if (k)
                        v ^= a.kernel[ct(k)];
                    int extra = linked < 0 ? 1 - int(v & 1) : int(merge && (v & 1));
                    int w = n - 2 * (pc(v) + extra) + 4 * h;
                    assert(w % 4 == 0);
                    out[2 * j + ((w & 4) != 0)] = 1;
                    if (out[2 * j] && out[2 * j + 1])
                        break;
                }
            }
    }
}

// Even entries only. For the 53D lower inclusion, restrict to indices >=12.
void even_sites(int left, int start, u a, Labels &out) {
    if (!left) {
        if (!(a & 127))
            out[2 * (a >> 7)] = out[2 * (a >> 7) + 1] = 1;
        return;
    }
    for (int x = start; x <= 64 - left; x++)
        even_sites(left - 1, x + 1, a ^ col[x], out);
}
