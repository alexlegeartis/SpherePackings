// Emit every normalized five-mask tuple capable of depth >= 26/4.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#ifdef __AVX2__
#include <immintrin.h>
#endif

using Byte = std::uint8_t;
using Mask = std::array<int, 4>;
constexpr int M = 8192;
struct alignas(32) Costs {
    Byte h[M];
};
int tag[5][128], w[128][128], order[128][128];
constexpr int sub[] = {0, 1, 14, 15, 22, 23, 24, 25};
std::vector<Mask> reps;
void append(int pos, int rank, Mask x) {
    if (pos == 4) {
        reps.push_back(x);
        return;
    }
    for (int i = 0; i < 128; ++i) {
        int f = i & 63, r = rank;
        if (!rank) {
            if (f > 1)
                continue;
            if (f)
                ++r;
        } else if (rank == 1 && std::find(sub, sub + 8, f) == sub + 8) {
            // The first independent element is b*t for b in F8, b!=0.
            // Every subfield element here has degree <=4.
            if (f % 2 || std::find(sub, sub + 8, f / 2) == sub + 8)
                continue;
            ++r;
        }
        x[pos] = i;
        append(pos + 1, r, x);
    }
}

#ifdef __AVX2__
alignas(32) Byte permutations[16][32];
#endif
void extend(const Costs &in, Costs &out, int block, int mask) {
    std::fill_n(out.h, M, Byte(100));
    for (int i = 0; i < 128; ++i) {
        int key = tag[block][i], cost = w[mask][i];
#ifdef __AVX2__
        __m256i shuffle = _mm256_load_si256((const __m256i *)permutations[key & 15]);
        __m256i v = _mm256_set1_epi8(char(cost));
        for (int j = 0; j < M; j += 32) {
            auto a = _mm256_load_si256((const __m256i *)(in.h + ((j ^ key) & ~31)));
            if (key & 16)
                a = _mm256_permute2x128_si256(a, a, 1);
            auto t = _mm256_add_epi8(_mm256_shuffle_epi8(a, shuffle), v);
            auto dest = (__m256i *)(out.h + j);
            _mm256_store_si256(dest, _mm256_min_epu8(_mm256_load_si256(dest), t));
        }
#else
        for (int j = 0; j < M; ++j)
            out.h[j] = std::min<int>(out.h[j], in.h[j ^ key] + cost);
#endif
    }
}

int main() {
    for (auto &row : tag)
        for (int &x : row)
            std::cin >> x;
    for (auto &row : w)
        for (int &x : row)
            std::cin >> x;
    if (!std::cin)
        return 1;
#ifdef __AVX2__
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j < 32; ++j)
            permutations[i][j] = (j ^ i) & 15;
#endif
    for (int m = 0; m < 128; ++m) {
        for (int i = 0; i < 128; ++i)
            order[m][i] = i;
        std::sort(order[m], order[m] + 128, [&](int i, int j) { return w[m][i] < w[m][j]; });
        if (w[m][order[m][0]] > 6)
            return 1;
    }
    append(0, 0, {});
    if (reps.size() != 540816)
        return 2;
    std::vector<Costs> pairs(4 * 128);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 128; ++j) {
            int b = (i & 1) + (i / 2) * 64;
            Byte *p = pairs[128 * i + j].h;
            std::fill_n(p, M, Byte(100));
            for (int a = 0; a < 128; ++a)
                for (int c = 0; c < 128; ++c) {
                    int k = tag[0][a] ^ tag[1][c];
                    p[k] = std::min<int>(p[k], w[b][a] + w[j][c]);
                }
        }
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < int(reps.size()); ++i) {
        auto b = reps[i];
        Costs three, four;
        extend(pairs[128 * ((b[0] & 1) + 2 * (b[0] >> 6)) + b[1]], three, 2, b[2]);
        extend(three, four, 3, b[3]);
        int ids[M], n = 0;
        for (int j = 0; j < M; ++j)
            if (four.h[j] >= 20)
                ids[n++] = j;
        if (!n)
            continue;
        for (int m = 0; m < 128; ++m) {
            // Testing the cheapest last label first is a bijection on
            // the target syndromes. Remaining labels can only lower cost.
            int a = order[m][0], best = 25;
            for (int t = 0; t < n; ++t) {
                int j = ids[t], score = four.h[j] + w[m][a];
                if (score <= best)
                    continue;
                int s = j ^ tag[4][a];
                for (int k = 1; k < 128 && score > best; ++k) {
                    int u = order[m][k];
                    score = std::min(score, four.h[s ^ tag[4][u]] + w[m][u]);
                }
                best = std::max(best, score);
            }
            if (best >= 26) {
#pragma omp critical
                std::cout << b[0] << " " << b[1] << " " << b[2] << " " << b[3] << " " << m
                          << " " << best << "\n";
            }
        }
    }
}
