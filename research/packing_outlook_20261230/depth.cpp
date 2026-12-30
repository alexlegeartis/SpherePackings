// Reuse the checked E7 tables, symmetry reduction and min-plus transforms.
#define main unused_a11_main
#include "../e7_a11_39_20261229/verify.cpp"
#undef main

void depth(int model) {
    constexpr int slopes[2][4] = {{1, 14, 15, 22}, {0, 1, 14, 15}};
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < 128; i++)
            tag[j][i] = (i & 63) + 64 * gf(slopes[model][j], i & 63) + 4096 * (i >> 6);
#ifdef __AVX2__
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 32; j++)
            shuf[i][j] = (j ^ i) & 15;
#endif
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
    long long total = 0;
    int masks = 0;
#pragma omp parallel for reduction(+ : masks,total) schedule(dynamic,32)
    for (int i = 0; i < int(reps.size()); i++) {
        const auto m = reps[i];
        Table tmp, out;
        extend(pairs[256 * m[0] + m[1]].d, tmp.d, 2, m[2]);
        extend(tmp.d, out.d, 3, m[3]);
        int n = 0;
        for (int v : out.d) {
            check(v <= 48 || v == 52, "unexpected squared depth above 6");
            n += v == 52;
        }
        if (n) {
            if (model == 0) {
                check(count(m.begin(), m.end(), 82) == 3 &&
                      count(m.begin(), m.end(), 0) == 1 && n == 72, "radical masks");
            }
            masks++;
            total += n;
        }
    }
    check(masks == 4 + model && total == 288 + model, "deep representatives");
    cout << "model " << model << ", representatives " << reps.size()
         << ", masks above 6: " << masks << ", syndromes on representatives: " << total << endl;
}

int main() {
    tables();
    symmetries();
    List group(504);
    iota(group.begin(), group.end(), 0);
    for (int flags = 0; flags < 16; flags++)
        visit(0, flags, {}, group);
    check(reps.size() == 2737881 && reps[0] == Mask{}, "mask enumeration");
    depth(0);
    depth(1);
}
