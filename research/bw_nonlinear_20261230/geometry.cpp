#include "supports.hpp"
// Translate the coordinates by a binary word. The BW labels are invariant.
z translate(z s, int shift) {
    z y = 0;
    for (int i = 0; i < 64; i++)
        y |= ((s >> i) & 1ull) << (i ^ shift);
    return y;
}
void nonzero_quadratic(int t, bool cut, Labels &out) {
    vector<z> seen;
    for (int ell = 0; ell < 128; ell++) {
        z word = 0;
        for (int j = 0; j < 64; j++) {
            u v = parity(ell & j) ^ (ell >> 6);
            for (u bits = normal[t]; bits; bits &= bits - 1) {
                u a = 63 ^ evenarr[ct(bits)];
                v ^= ((j & a) == a);
            }
            word |= z(v) << j;
        }
        if (__builtin_popcountll(word) > 28)
            continue;
        if (cut) {
            if ((word & 1023) || ((word >> 10 ^ word >> 11) & 1))
                continue;
        } else {
            if (find(seen.begin(), seen.end(), word) != seen.end())
                continue;
            for (int i = 0; i < 64; i++)
                seen.push_back(translate(word, i));
        }
        vector<int> p, free_sites;
        for (int j = 0; j < 64; j++)
            if (word >> j & 1)
                p.push_back(j);
            else if (!cut || j >= 12)
                free_sites.push_back(j);
        fill_support(p, free_sites, cut, out);
    }
}

int main() {
    prepare();
    coordinates();
    // Bind the computed model to the reference code and exported U graph.
    for (int i = 0; i < 16; i++) {
        u label;
        cin >> label;
        assert(cin && label == basis[i + (i == 15)]);
    }
    int num = 0;
    for (int i = 1; i < 65536; i++) {
        int x = (i & 32767) + 2 * (i & 32768);
        if (F[x] > 0) {
            int key;
            cin >> key;
            assert(cin && key == i);
            num++;
        }
    }
    assert(num == 1919);
    cout << "Checked S, U, and all " << num << " forbidden nonzero differences in U" << endl;
    int counts[2048][5] = {};
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < 2048; i++) {
        Labels full{}, cut{};
        if (i) {
            nonzero_quadratic(i, true, cut);
            nonzero_quadratic(i, false, full);
        } else {
            for (int k : {4, 6}) {
                even_sites(k, 0, 0, full);
                even_sites(k, 12, 0, cut);
            }
            full[1] = cut[1] = 1;
        }
        for (int j = 0; j < 65536; j++) {
            u key = high[i] ^ low[j];
            assert(full[j] == cut[j]);
            if (key == 0) {
                assert(!full[j]);
                continue;
            }
            int c = F[key];
            assert(full[j] == (c > 0));
            assert(quadratic(key) == (c == -297 || c == 215));
            int k = c == -41 ? 0 : c == -297 ? 1 : c == 215 ? 2 : c == 2007 ? 3 : 4;
            assert(k != 4 || c == 10199);
            counts[i][k]++;
        }
    }
    int values[] = {-41, -297, 215, 2007, 10199};
    int expect[] = {64921472, 25804800, 41271296, 2209960, 10199};
    for (int k = 0; k < 5; k++) {
        int n = 0;
        for (auto &r : counts)
            n += r[k];
        assert(n == expect[k]);
        cout << "F = " << values[k] << ", differences " << n
             << (k < 2 ? ", safe" : ", short already in dimension 53") << endl;
    }
    cout << "All 27-bit differences checked. Character bound " << (75735 + 41) / (23 + 41) << endl;

    int m;
    if (cin >> m) {
        assert(m > 0 && m <= 1184);
        vector<u> a(m);
        int ordered = 0;
        for (int i = 0; i < m; i++) {
            u label;
            cin >> label;
            assert(cin && label < N);
            a[i] = from_label(label);
            for (int j = 0; j < i; j++) {
                int f = F[a[i] ^ a[j]];
                if (f >= 0) {
                    cerr << "Conflicting or duplicate labels at indices " << j << " and " << i
                         << endl;
                    return 2;
                }
                if (f == -297)
                    ordered += 2;
            }
        }
        assert(4 * ordered <= m * (1184 - m));
        cout << "Candidate valid, ordered q=1 pairs " << ordered << ", density ratio in 53-64D "
             << m << "/1024" << endl;
    }
}
