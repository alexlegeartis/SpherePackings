// Certified enumeration in two mutually orthogonal 40-dimensional lattices.
// Input is produced by verify.py. No floating-point arithmetic is used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <omp.h>

using i64 = std::int64_t;
using u64 = std::uint64_t;
using std::array;
using std::vector;
constexpr int N = 40, split = 34, fixed_bits = 11;
constexpr int bucket_count = 1 << fixed_bits, tail = N - fixed_bits;
constexpr int S = 1 << 19;
using Tuple = array<std::int8_t, N>;
i64 radius;
void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid input or arithmetic limit");
}
struct Form {
    u64 transfer[N];
    int d[N], epsilon[N], initial[N];
    alignas(32) int mu[N][N];
    void read() {
        for (auto &x : transfer) { std::cin >> x; require(x < (u64(1) << N)); }
        for (auto &x : d) { std::cin >> x; require(x >= 2048 && x <= 32*4096); }
        for (auto &x : epsilon) { std::cin >> x; require(x >= 0 && x < 16384); }
        for (auto &x : initial) { std::cin >> x; require(std::abs(i64(x)) < 32*S); }
        for (auto &row : mu) for (auto &x : row) {
            std::cin >> x;
            require(std::abs(i64(x)) <= S/2);
        }
        require(bool(std::cin));
    }
};
Form form[2];

// u is an outward-rounded lower bound on the primary squared length.
struct Item { u64 key; i64 u; Tuple z; };
struct Work { u64 key; i64 u; Tuple z; };
using Buckets = array<vector<Item>, bucket_count>;

struct State {
    const Form &g;
    Tuple x{};
    alignas(32) int centers[N][N]{};
    u64 nodes = 0;
    explicit State(const Form &a) : g(a) {
        std::copy_n(g.initial, N, centers[N-1]);
    }
    void descend(int k, int v) {
        x[k] = std::int8_t(v);
        if (!k) return;
        // |initial| + 39 * 127 * (S/2) < 2^31.
        int *to = centers[k-1], *from = centers[k];
        const int *row = g.mu[k];
        #pragma omp simd
        for (int j=0; j<k; ++j) to[j] = from[j] + v*row[j];
    }
    // Visit integers in order of distance from the rational midpoint.
    // Once cost exceeds budget, all later choices are excluded.
    template<int stride, class F>
    inline void choices(int k, i64 budget, int bit, F &&visit) {
        int c = centers[k][k], e = g.epsilon[k];
        int nearest = bit - ((c + bit*S + stride*S/2) >> (stride == 1 ? 19 : 20))*stride;
        int direction = (c + S*nearest > 0) ? -stride : stride;
        for (int t=0;; ++t) {
            int v = nearest + ((t & 1) ? direction : -direction)*((t+1)/2);
            int a = std::abs(c + S*v);
            if (a > 11*S) break;
            i64 low = std::max(0, a-e);
            i64 cost = low*low*g.d[k];
            if (cost > budget) break;
            if (v >= -127 && v <= 127) visit(v, cost);
        }
    }
};

struct First : State {
    using State::State;
    template<bool prepare>
    void enumerate(int k, i64 used, u64 key, vector<Work> &work, Buckets *data) {
        ++nodes;
        choices<1>(k, radius/2-used, 0, [&](int v, i64 cost) {
            u64 next = key ^ ((v%2) ? g.transfer[k] : 0);
            descend(k, v);
            if constexpr (prepare) {
                if (k == split) { work.push_back({next,used+cost,x}); return; }
            }
            if (k) enumerate<prepare>(k-1,used+cost,next,work,data);
            else (*data)[next >> tail].push_back({next,used+cost,x});
        });
    }
    void resume(const Work &w, vector<Work> &work, Buckets &data) {
        for (int k=N-1; k>=split; --k) descend(k,w.z[k]);
        enumerate<false>(split-1,w.u,w.key,work,&data);
    }
};

// A node stores the least primary cost of its descendants. When the
// next bit is fixed by the bucket, only that parity needs a visit.
struct Node { int child[2] = {-1,-1}; i64 least = INT64_MAX; };
struct Second : State {
    using State::State;
    vector<Node> tree;
    vector<Item> items;
    vector<int> previous;
    vector<array<Tuple,2>> answers;
    void insert(int idx) {
        const auto &w = items[idx];
        int p = 0;
        for (int k=tail-1; k>=0; --k) {
            tree[p].least = std::min(tree[p].least,w.u);
            int b = (w.key >> k)&1;
            if (!k) {
                previous[idx] = tree[p].child[b];
                tree[p].child[b] = idx;
                break;
            }
            if (tree[p].child[b] < 0) {
                tree[p].child[b] = int(tree.size());
                tree.emplace_back();
            }
            p = tree[p].child[b];
        }
    }
    void visit(int k, i64 used, int p, u64 prefix) {
        ++nodes;
        const Node &u = tree[p];
        i64 budget = radius-u.least-used;
        if (budget < 0) return;
        if (k >= tail) {
            choices<2>(k,budget,(prefix >> k)&1,[&](int v,i64 cost) {
                descend(k,v);
                visit(k-1,used+cost,p,prefix);
            });
        } else {
            choices<1>(k,budget,0,[&](int v,i64 cost) {
                int next = u.child[unsigned(v)&1];
                if (next < 0) return;
                descend(k,v);
                if (k) {
                    if (tree[next].least + used + cost <= radius)
                        visit(k-1,used+cost,next,prefix);
                } else for (int j=next; j>=0; j=previous[j]) {
                    if (items[j].u+used+cost <= radius)
                        answers.push_back({items[j].z,x});
                }
            });
        }
    }
    void run(int b, const vector<Buckets> &pools) {
        items.clear();
        for (auto &pool : pools) items.insert(items.end(),pool[b].begin(),pool[b].end());
        if (items.empty()) return;
        tree.clear(); tree.emplace_back();
        require(items.size() < INT32_MAX / tail);
        previous.resize(items.size());
        for (int i=0; i<int(items.size()); ++i) insert(i);
        visit(N-1,0,0,u64(b) << tail);
    }
};

int main() {
    std::cin >> radius;
    require(radius > 0 && radius < (i64(46)<<50));
    for (auto &g : form) g.read();
    for (int side : {0,1}) {
        auto start = omp_get_wtime();
        vector<Buckets> pools(omp_get_max_threads());
        vector<Work> work;
        First first(form[side]);
        first.enumerate<true>(N-1,0,0,work,nullptr);
        require(work.size() < INT32_MAX);
        u64 primary=first.nodes, secondary=0, size=0, leaves=0;
        #pragma omp parallel reduction(+:primary,size)
        {
            First a(form[side]);
            auto &pool = pools[omp_get_thread_num()];
            #pragma omp for schedule(dynamic)
            for (int j=0; j<int(work.size()); ++j) a.resume(work[j],work,pool);
            primary+=a.nodes;
            for (auto &v : pool) size+=v.size();
        }
        std::cerr << "side " << side << " primary nodes " << primary
                  << " keys " << size << " seconds " << omp_get_wtime()-start << std::endl;
        #pragma omp parallel reduction(+:secondary,leaves)
        {
            Second b(form[1-side]);
            #pragma omp for schedule(dynamic)
            for (int i=0; i<bucket_count; ++i) b.run(i,pools);
            secondary+=b.nodes;
            leaves+=b.answers.size();
            #pragma omp critical
            for (auto &pair : b.answers) {
                for (int j : {side,1-side}) for (int x : pair[j]) std::cout << x << " ";
                std::cout << "\n";
            }
        }
        std::cout.flush();
        std::cerr << "side " << side << " secondary nodes " << secondary
                  << " survivors " << leaves << " seconds " << omp_get_wtime()-start << std::endl;
    }
    require(bool(std::cout));
}
