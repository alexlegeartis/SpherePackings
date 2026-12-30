#include "supports.hpp"
// Extend the exact difference test to all 32-bit labels in 64D.
// Store each map by its images of the 32 standard label vectors.
struct Map {
    u column[32];
    u operator()(u v) const {
        u r = 0;
        for (; v; v &= v - 1)
            r ^= column[ct(v)];
        return r;
    }
    void check(const vector<u> &characters) const {
        vector<u> moved;
        for (int i = 0; i < 32; i++)
            assert((*this)(column[i]) == (1u << i));
        for (u word : characters) {
            u dual = 0;
            for (int i = 0; i < 32; i++)
                dual |= u(parity(word & column[i])) << i;
            moved.push_back(dual);
        }
        sort(moved.begin(), moved.end());
        assert(moved == characters);
    }
};
// ROOTS are the eight rows from the reference chain.
int root[8][8];
u syndrome(u mask) {
    u value = 0;
    for (u v = mask; v; v &= v - 1)
        value ^= ct(v);
    return value;
}
// Allowed syndromes from reducing the equations modulo four. A single
// chosen weight-two pattern (or zero) works through the last possible cut.
constexpr u patterns[8] = {0, 192, 160, 96, 136, 72, 40, 24};
void slices(const vector<u> &characters) {
    for (int cut = 1; cut <= 8; cut++) {
        u possible = 0;
        for (u mask = 0; mask < 256; mask += 2) {
            if (parity(mask))
                continue;
            bool ok = true;
            for (int k = 0; k < cut; k++) {
                int s = 0;
                for (int j = 0; j < 8; j++)
                    if (mask >> j & 1)
                        s += root[k][j];
                if (s % 4)
                    ok = false;
            }
            if (ok)
                possible |= 1u << syndrome(mask);
        }
        u expected = cut == 1 ? 255 : cut <= 4 ? 15 : cut == 5 ? 5 : 1;
        assert(possible == expected);
        for (int i = 0; i < 8; i++)
            if (possible >> i & 1) {
                u m = patterns[i];
                assert(syndrome(m) == u(i) && pc(m) == (i ? 2 : 0));
                for (int k = 0; k < cut; k++) {
                    int s = 0;
                    for (int j = 0; j < 8; j++)
                        if (m >> j & 1)
                            s += root[k][j];
                    assert(s == 0);
                }
            }
        u space = 0;
        for (int k = 0; k < 31; k++) {
            u complement = 63 ^ evenarr[k];
            if (complement >= 8 || (possible >> (7 ^ complement) & 1))
                space |= 1u << k;
        }
        int count = 0;
        for (u a : characters)
            count += !(a & space);
        cout << 64 - cut << "D bits " << pc(space) << ", trivial characters " << count << ", bound "
             << 75776 / (41 + count) << endl;
    }
}
// For each four-subset pattern, a short vector with the prescribed
// first eight z coordinates suffices. Other sites are unrestricted.
void verify_lifts(u bits, const Map &reduce) {
    Labels witness{};
    if (bits == 0) {
        for (int k : {4, 6})
            even_sites(k, 8, 0, witness);
        witness[1] = 1;
    } else {
        u sigma = 0;
        z poly = 0;
        for (u v = bits; v; v &= v - 1) {
            u a = 63 ^ evenarr[ct(v)];
            if (a < 8)
                sigma ^= 7 ^ a;
            for (u j = 0; j < 64; j++)
                if ((j & a) == a)
                    poly ^= 1ull << j;
        }
        u pattern = patterns[sigma];
        int matched = 0;
        for (int ell = 0; ell < 64; ell++) {
            z word = poly;
            for (int j = 0; j < 64; j++)
                word ^= z(parity(j & ell)) << j;
            if ((word & 255) != pattern)
                continue;
            matched++;
            if (__builtin_popcountll(word) > 28)
                continue;
            vector<int> p, free_sites;
            for (int j = 0; j < 64; j++)
                if (word >> j & 1)
                    p.push_back(j);
                else if (j >= 8)
                    free_sites.push_back(j);
            fill_support(p, free_sites, false, witness, sigma ? (parity(sigma) ? -1 : 1) : 0);
        }
        assert(matched == 8);
    }
    u base = reduce(bits);
    assert(base < N);
    u a[256] = {}, b[256] = {};
    for (int j = 1; j < 256; j *= 2) {
        u first = from_label(reduce(to_label(low[j])));
        u second = from_label(reduce(to_label(low[j << 8])));
        for (int k = 0; k < j; k++) {
            a[k + j] = a[k] ^ first;
            b[k + j] = b[k] ^ second;
        }
    }
    base = from_label(base);
    for (int j = 0; j < 65536; j++) {
        u key = base ^ a[j & 255] ^ b[j >> 8];
        if (bool(witness[j]) != bool(key && F[key] > 0)) {
#pragma omp critical
            cerr << "Mismatch " << bits << " " << j << " " << F[key] << " " << int(witness[j])
                 << endl;
            abort();
        }
    }
}
int main() {
    vector<u> characters;
    prepare(&characters);
    sort(characters.begin(), characters.end());
    assert(characters[0] > 0);
    int idx[64] = {};
    u four = 0;
    for (int k = 0; k < 32; k++) {
        idx[evenarr[k]] = k;
        if (pc(evenarr[k]) == 4)
            four |= 1u << k;
    }
    Map toggle[64], sign[64];
    for (u pair : pairmask) {
        for (int k = 0; k < 32; k++) {
            u s = evenarr[k];
            toggle[pair].column[k] = 1u << idx[s ^ pair];
            sign[pair].column[k] = (1u << k) ^ ((s & pair) == pair ? toggle[pair].column[k] : 0u);
        }
        toggle[pair].check(characters);
        sign[pair].check(characters);
        assert(sign[pair](~0u) != ~0u);
    }
    vector<Map> maps;
    for (u pair : pairmask)
        for (u t : pairmask)
            if (pc(pair & t) == 1) {
                Map f;
                for (int i = 0; i < 32; i++) {
                    f.column[i] = toggle[t](sign[pair](toggle[t](1u << i)));
                    for (u v = f.column[i]; v; v &= v - 1)
                        assert(pc(evenarr[ct(v)]) == pc(evenarr[i]));
                }
                maps.push_back(f);
            }
    vector<u> seeds;
    for (int i = 0; i < 32; i++)
        if (four >> i & 1)
            seeds.push_back(1u << i);
    assert(seeds.size() == 15);
    // Enumerate the orbits of the four-subset bits, recording a word in W in each orbit.
    vector<u> words(32768);
    for (int j = 1; j < 32768; j++)
        words[j] = words[j & (j - 1)] ^ seeds[ct(j)];
    sort(words.begin(), words.end());
    vector<int> visited(32768);
    vector<Map> reduce(32768);
    int components = 0;
    for (int j = 0; j < 32768; j++)
        if (!visited[j]) {
            components++;
            assert(words[j] < N);
            for (int i = 0; i < 32; i++)
                reduce[j].column[i] = 1u << i;
            vector<int> queue = {j};
            visited[j] = 1;
            bool intersects = false;
            for (int k = 0; k < int(queue.size()); k++) {
                u v = words[queue[k]];
                if (v < N)
                    intersects = true;
                for (auto &f : maps) {
                    u w = f(v);
                    assert(!(w & ~four));
                    int a = lower_bound(words.begin(), words.end(), w) - words.begin();
                    assert(a < 32768 && words[a] == w);
                    if (!visited[a]) {
                        for (int i = 0; i < 32; i++)
                            reduce[a].column[i] = reduce[queue[k]](f.column[i]);
                        queue.push_back(a);
                        visited[a] = 1;
                    }
                }
            }
            assert(intersects);
        }
    assert(components == 4);
    cout << "64D full 32-bit model, 30 character symmetries, " << components
         << " orbits on 32768 four-subset patterns, bound " << 75776 / 41 << endl;

    for (auto &row : root)
        for (int &x : row) {
            cin >> x;
            assert(cin);
        }
    coordinates();
    slices(characters);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 32768; i++)
        verify_lifts(words[i], reduce[i]);
    cout << "Short-vector witnesses checked for all 2^31 labels with top bit zero in the deepest "
            "applicable cut down to 56D"
         << endl;
}
