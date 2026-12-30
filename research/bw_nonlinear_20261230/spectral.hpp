#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>
#ifdef NDEBUG
#error Enable assertions to run the integer checks
#endif

using namespace std;
using u = uint32_t;
using z = uint64_t;
inline int pc(u x) { return __builtin_popcount(x); }
inline int ct(u x) {
    assert(x);
    return __builtin_ctz(x);
}
inline int parity(u x) { return __builtin_parity(x); }

constexpr int N = 1 << 27;
// First 10 coordinates are the known code, then the polar radical of W,
// two projections of singular shifts, and the ten paired coordinates.
constexpr u basis[27] = {5926983,   684428,   8550377,  13838795, 4982259,  15639102, 11310775,
                         102918433, 32445830, 77024549, 1,        2,        4,        8,
                         16,        23350,    177561,   89653248, 33837452, 68866444, 64783973,
                         97233,     21529494, 33588118, 81953686, 82884108, 123778458};
inline u to_label(u index) {
    u x = 0;
    for (; index; index &= index - 1)
        x ^= basis[ct(index)];
    return x;
}
inline u polar(u x) {
    return ((x & 1023) << 17) ^ (x >> 17) ^ ((x & 32768) << 1) ^ ((x & 65536) >> 1);
}
inline int quadratic(u x) { return parity((x >> 17) & x) ^ ((x >> 15 & 3) == 3); }
inline u reverse32(u a) {
    a = ((a & 0x55555555) << 1) | ((a >> 1) & 0x55555555);
    a = ((a & 0x33333333) << 2) | ((a >> 2) & 0x33333333);
    a = ((a & 0xf0f0f0f) << 4) | ((a >> 4) & 0xf0f0f0f);
    return __builtin_bswap32(a);
}
inline u from_label(u v) {
    static const auto inv = []() {
        array<u, 27> rows{}, sums{};
        for (int j = 0; j < 27; j++) {
            u t = basis[j], x = 1 << j;
            assert(t < N);
            while (t) {
                int i = ct(t);
                if (rows[i])
                    t ^= rows[i], x ^= sums[i];
                else {
                    rows[i] = t;
                    sums[i] = x;
                    break;
                }
            }
            assert(t != 0);
        }
        for (int i = 26; i >= 0; i--) {
            for (u w = rows[i] ^ (1u << i); w; w &= w - 1)
                sums[i] ^= sums[ct(w)];
        }
        return sums;
    }();
    u h = 0;
    for (; v; v &= v - 1)
        h ^= inv[ct(v)];
    return h;
}

int F[N];
u evenarr[32], pairmask[15];
inline void walsh(int *x, int n) {
    for (int h = 1; h < n; h *= 2) {
#pragma omp parallel for schedule(static) if (n >= 1048576)
        for (int i = 0; i < n; i += 2 * h) {
            for (int j = i; j < i + h; j++) {
                int a = x[j], b = x[j + h];
                x[j] = a + b;
                x[j + h] = a - b;
            }
        }
    }
}
void prepare(vector<u> *character_masks = nullptr) {
    int ne = 0, np = 0;
    for (u s = 0; s < 64; s++) {
        if (pc(s) % 2 == 0)
            evenarr[ne++] = s;
        if (pc(s) == 2)
            pairmask[np++] = s;
    }
    assert(ne == 32 && np == 15);
    for (int i = 0; i < 27; i++) {
        assert(from_label(basis[i]) == (1u << i));
        u x = basis[i];
        assert(!parity(x & reverse32(x) & 65535u));
        for (int j = 0; j < 27; j++)
            assert(parity(reverse32(x) & basis[j]) == int(polar(1u << i) >> j & 1));
    }
    // Make the multiset of characters using the Pfaffian recursion.
    int count = 0;
    for (u t = 0; t < (1u << 15); t++) {
        u bits[64] = {1};
        for (int j = 0; j < 15; j++)
            bits[pairmask[j]] = (t >> j) & 1;
        for (u s : evenarr) {
            if (pc(s) < 4)
                continue;
            u b = s & -s;
            for (u v = s ^ b; v; v &= v - 1) {
                u e = (v & -v) ^ b;
                bits[s] ^= bits[e] & bits[s ^ e];
            }
        }
        for (int j = 0; j < 32; j++) {
            u v = 0;
            for (int k = 0; k < 32; k++)
                v |= bits[evenarr[k] ^ evenarr[j]] << k;
            if (ct(v) != j)
                continue;
            u key = 0;
            for (int k = 0; k < 27; k++)
                key |= parity(reverse32(v) & basis[k]) << k;
            if (character_masks)
                character_masks->push_back(reverse32(v));
            F[key]++;
            count++;
        }
    }
    assert(count == 75735 && F[0] == 23);
    walsh(F, N);
    assert(F[0] == 75735);
    for (int j = 1; j < 1024; j++)
        assert(F[j] == -41);
}
