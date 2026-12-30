#include "spectral.hpp"
struct Gauss {
    u ps[27] = {}, mask = 0;
    void add(u x) {
        while (x) {
            int j = ct(x);
            if (ps[j])
                x ^= ps[j];
            else {
                ps[j] = x;
                mask |= 1u << j;
                break;
            }
        }
    }
    u lift(u v) {
        for (int j = 26; j >= 0; j--)
            if ((mask >> j & 1) && parity(ps[j] & v))
                v |= 1u << j;
        return v;
    }
};
// Search in the quotient of the polar complement by the sampled subspace.
struct Work {
    int D, L, target;
    u H[256], vectors[16], V[65536], sol[32];
    alignas(64) uint8_t ok[65536];
    int vals[65536];
    z tot = 0, odd = 0;
    void setup(int d) {
        D = d;
        L = 1 << D;
        target = 1024 / L;
    }
    bool dfs(int depth, int *c, int size) {

        if (depth >= target)
            return true;
        int q[32768];
        for (int i = 0; size - i + depth >= target; i++) {
            int m = 0, v = c[i];
            sol[depth] = v;
            for (int j = i + 1; j < size; j++) {
                q[m] = c[j];
                m += ok[v ^ c[j]];
            }
            if (m + depth + 1 >= target && dfs(depth + 1, q, m))
                return true;
        }
        return false;
    }
    void test(int seed, int retain) {
        mt19937 rng(seed);
        Gauss A, B;
        H[0] = 0;
        for (int j = 0; j < D; j++) {
            u v;
            int draws = 0;
            for (;;) {
                if (++draws > 1000000)
                    abort();
                if (j < retain)
                    v = rng() % 1024;
                else
                    v = B.lift((rng() & ((1 << 27) - 1)) & ~B.mask);
                int k = 0;
                for (; k < (1 << j); k++)
                    if (F[v ^ H[k]] != -41)
                        break;
                if (k == (1 << j))
                    break;
            }
            for (int i = 0; i < 1 << j; i++)
                H[(1 << j) + i] = v ^ H[i];
            A.add(v);
            B.add(polar(v));
        }
        assert(pc(A.mask) == D && pc(B.mask) == D);
        for (int j = 0; j < 27; j++)
            if (A.mask >> j & 1)
                B.add(1u << j);
        assert(pc(B.mask) == 2 * D);
        int t = 0;
        for (int j = 0; j < 27; j++)
            if (!(B.mask >> j & 1))
                vectors[t++] = B.lift(1u << j);
        assert(t == 15);
        V[0] = 0;
        ok[0] = 0;
        int n = 0;
        for (int i = 1; i < (1 << t); i++) {
            u x = V[i] = V[i & (i - 1)] ^ vectors[ct(i)];
            int k = 0;
            for (; k < L; k++)
                if (F[x ^ H[k]] >= 0)
                    break;
            ok[i] = (k == L);
            if (ok[i]) {
                vals[n++] = i;
                odd += quadratic(x);
            }
        }
        tot += n;
        assert(n < 32768);
        if (dfs(0, vals, n)) {
#pragma omp critical
            {
                cout << "WIN " << seed;
                for (int j = 0; j < D; j++)
                    cout << " " << H[1 << j];
                cout << ": ";
                for (int j = 0; j < target; j++)
                    cout << " " << V[sol[j]];
                cout << endl;
            }
            exit(2);
        }
    }
};

int main(int argc, char **argv) {
    prepare();
    int n = argc > 1 ? atoi(argv[1]) : 50000;
    for (int keep : {0, 2, 4, 5}) {
        vector<Work> workers(omp_get_max_threads());
        for (auto &w : workers)
            w.setup(6);
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < n; i++)
            workers[omp_get_thread_num()].test(i, keep);
        z total = 0, odd = 0;
        for (auto &w : workers)
            total += w.tot, odd += w.odd;
        cout << "Initial generators drawn in S " << keep << ", trials " << n
             << ", candidate cosets " << total << ", q=1 " << odd << ", no 17-coset packing"
             << endl;
    }
}
