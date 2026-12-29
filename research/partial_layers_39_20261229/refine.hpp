// Refine each of the FCC candidates by all four radical coordinates.
// We may choose a new row space on each of the 16 slices. Within a slice
// find a coloring of the compatibility graph by the remaining cell labels.
namespace refinement {
constexpr int T = 1 << 18;
int canonical_low(Space &u) {
    for (int &row : u)
        row %= T;
    auto [a, b, c] = u;
    int x[8] = {0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c};
    sort(x, x + 8);
    int q = unique(x, x + 8) - x;
    u = {q > 1 ? x[1] : 0, q > 2 ? x[2] : 0, q > 4 ? x[4] : 0};
    return q;
}

// Look for a map L(s) = g times ell(s). For every nonzero s, L(s)
// must be attained on the short words in that syndrome. Eliminate over
// F_2 and check the resulting map on every missing value.
bool selector(const array<List, 8> &missing, int q) {
    if (missing[0].empty())
        return true;
    for (int g = 1; g < q; g++) {
        int pivot[13] = {};
        auto impose = [&](int x) {
            while (x >= 2) {
                int i = 30 - __builtin_clz(unsigned(x));
                if (!pivot[i]) {
                    pivot[i] = x;
                    return true;
                }
                x ^= pivot[i];
            }
            return !x;
        };
        bool ok = true;
        for (int x : missing[0])
            ok &= impose(2 * x + 1);
        for (int x : missing[g])
            ok &= impose(2 * x);
        if (!ok)
            continue;
        int ell = 0;
        for (int i = 0; i < 13; i++)
            if (dot(pivot[i], 2 * ell + 1))
                ell |= 1 << i;
        for (int j = 0; j < q; j++)
            for (int x : missing[j])
                require(g * dot(ell, x) != j, "refined projection");
        return true;
    }
    return false;
}

void check(vector<Space> spaces) {
    // At fixed e_1,...,e_4 only the low 18 bits may differ.
    for (auto &u : spaces)
        canonical_low(u);
    sort(spaces.begin(), spaces.end());
    spaces.erase(unique(spaces.begin(), spaces.end()), spaces.end());
    vector<List> low(S);
    for (int s = 1; s < S; s++)
        low[s].assign(forbidden[s].begin(),
                      lower_bound(forbidden[s].begin(), forbidden[s].end(), T));
    int full = 0, solved = 0;
#pragma omp parallel for reduction(+ : full, solved) schedule(dynamic, 32)
    for (int i = 0; i < int(spaces.size()); i++) {
        Space basis = spaces[i];
        int q = canonical_low(basis);
        full += q == 8;
        auto [a, b, c] = basis;
        vector<uint8_t> proj(T);
        for (int j = 0; j < T; j++)
            proj[j] = dot(a, j) + 2 * dot(b, j) + 4 * dot(c, j);
        array<List, 8> missing;
        for (int s = 1; s < S; s++) {
            int present = 0;
            for (int x : low[s]) {
                present |= 1 << proj[x];
                if (present == (1 << q) - 1)
                    break;
            }
            for (int j = 0; j < q; j++)
                if (!(present & (1 << j)))
                    missing[j].push_back(s);
        }
        solved += selector(missing, q);
    }
    cout << "Refined spaces " << spaces.size() << ", index 128 cases " << full
         << ", certified projections " << solved << endl;
    require(solved == int(spaces.size()), "unresolved refined space");
}
} // namespace refinement
