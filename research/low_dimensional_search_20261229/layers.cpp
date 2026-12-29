// Exhaustive completion tests for 9D and 10D sixth-period layers.
// GNU C++17 for bitset::_Find_first. No node or time limits.
#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using namespace std;
using Word = array<unsigned char, 5>;
using Seed = vector<Word>;
using Columns = array<int, 5>;
constexpr int WIDTH = 12288;
using Bits = bitset<WIDTH>;

void check(bool ok) {
    if (!ok) throw logic_error("layer certificate failed");
}

// A column is encoded in base 3, least significant digit first.
// Relabel the three symbols in order of appearance in the permuted rows.
int relabel(int column, const vector<int>& perm) {
    int a[4], m[3] = {-1,-1,-1}, next = 0;
    for (int& x : a) { x = column % 3; column /= 3; }
    int t = 1, out = 0;
    for (int j : perm) {
        if (m[a[j]] < 0) m[a[j]] = next++;
        out += t*m[a[j]];
        t *= 3;
    }
    return out;
}

vector<Seed> representatives(int length) {
    set<Columns> seeds{Columns{}};
    int base = 1;
    for (int n = 1; n <= length; ++n, base *= 3) {
        set<Columns> extended;
        vector<int> perm(n);
        iota(perm.begin(), perm.end(), 0);
        vector<vector<int>> maps;
        do {
            vector<int> table;
            for (int i = 0; i < base*3; ++i) table.push_back(relabel(i, perm));
            maps.push_back(table);
        } while (next_permutation(perm.begin(), perm.end()));
        for (auto s : seeds) for (int i = 0; i < 243; ++i) {
            Columns next = s;
            int k = i;
            for (int& a : next) { a += base*(k % 3); k /= 3; }
            bool legal = true;
            for (int t = 1; t < base; t *= 3) {
                int d = 0;
                for (int c : next) d += c/t%3 != c/base;
                if (d < 3) legal = false;
            }
            if (!legal) continue;
            Columns canonical = next;
            canonical.fill(1000);
            for (const auto& table : maps) {
                Columns p = next;
                for (int& a : p) a = table[a];
                sort(p.begin(), p.end());
                canonical = min(canonical, p);
            }
            extended.insert(canonical);
        }
        seeds.swap(extended);
        check(seeds.size() == array<size_t,5>{0,1,3,14,84}[n]);
    }
    vector<Seed> result;
    for (auto cols : seeds) {
        Seed s(length);
        for (auto& row : s) for (int j = 0; j < 5; ++j) {
            row[j] = cols[j] % 3;
            cols[j] /= 3;
        }
        result.push_back(s);
    }
    return result;
}

int gap[36][36];
int representative[36];
using Triple = array<int, 3>;
map<Triple, vector<int>> classes;

void setup() {
    // The triangular coordinates of index u are (u%6,u/6).
    for (int u = 0; u < 36; ++u) for (int v = 0; v < 36; ++v) {
        int x = u%6-v%6, y = u/6-v/6;
        int d = 1000;
        for (int a : {x-6,x,x+6}) for (int b : {y-6,y,y+6})
            d = min(d, 2*(a*a-a*b+b*b));
        gap[u][v] = d;
    }
    for (int u = 0; u < 36; ++u)
        classes[{gap[u][0],gap[u][16],gap[u][26]}].push_back(u);
    check(classes.size() == 10);
    for (auto& [g, symbols] : classes) {
        // The two simple reflections fix each of 0,16,26.
        set<int> orbit{symbols[0]};
        for (int iter = 0; iter < 6; ++iter) {
            auto old = orbit;
            for (int u : old) {
                int x = u%6, y = u/6;
                orbit.insert((y-x+6)%6 + 6*y);
                orbit.insert(x + 6*((x-y+6)%6));
            }
        }
        check(orbit == set<int>(symbols.begin(), symbols.end()));
        for (int u : symbols) representative[u] = symbols[0];
    }
}

bool compatible(const Word& x, const Word& y) {
    int d = 0;
    for (int j = 0; j < 5; ++j) d += gap[x[j]][y[j]];
    return d >= 72;
}

bool outside(const Word& x, bool full) {
    for (int u : x) {
        if (full ? gap[u][0]%6 != 0 : (u != 0 && u != 16 && u != 26)) return true;
    }
    return false;
}

Word canonical(Word w) {
    for (auto& a : w) a = representative[a];
    return w;
}

struct Clique {
    vector<Bits> adj;
    long long nodes = 0;
    // Greedy independent color classes give a clique bound for every
    // prefix. Branch on the last vertex of a putative clique.
    bool clique(Bits available, int need) {
        if (!need) return true;
        if (int(available.count()) < need) return false;
        ++nodes;
        vector<int> branch;
        int color = 0;
        for (Bits uncolored = available; uncolored.any();) {
            ++color;
            Bits independent = uncolored;
            while (independent.any()) {
                int v = independent._Find_first();
                if (color >= need) branch.push_back(v);
                uncolored.reset(v);
                independent.reset(v);
                independent &= ~adj[v];
            }
        }
        for (auto it = branch.rbegin(); it != branch.rend(); ++it) {
            int v = *it;
            if (clique(available & adj[v], need-1)) return true;
            available.reset(v);
        }
        return false;
    }

    template<class T, class Test>
    bool contains(const vector<T>& pool, int need, Test edge) {
        if (int(pool.size()) < need) return false;
        check(pool.size() <= WIDTH);
        adj.clear();
        adj.resize(pool.size());
        Bits available;
        for (size_t a = 0; a < pool.size(); ++a) {
            available.set(a);
            for (size_t b = 0; b < a; ++b) if (edge(pool[a],pool[b])) {
                adj[a].set(b);
                adj[b].set(a);
            }
        }
        return clique(available, need);
    }
};

// The 9D model has four triangular coordinates and one axial residue.
using Point = array<int,5>;

bool compatible9(const Point& x, const Point& y) {
    int diff = abs(x[4]-y[4]);
    int h = min(diff,6-diff), cost = 2*h*h;
    for (int j = 0; j < 4; ++j) cost += gap[x[j]][y[j]];
    return cost >= 72;
}

Point orbit9(const Point& x) {
    // The pair of distances determines the full planar triple.
    // The first plane has two coincident letters. In the last three
    // planes one may exchange the two anchor letters simultaneously.
    Point a{}, b{};
    a[0] = b[0] = gap[x[0]][0];
    a[4] = b[4] = min(x[4],6-x[4]);
    for (int j = 1; j <= 3; ++j) {
        a[j] = 64*gap[x[j]][0]+gap[x[j]][16];
        b[j] = 64*gap[x[j]][16]+gap[x[j]][0];
    }
    sort(a.begin()+1,a.begin()+4);
    sort(b.begin()+1,b.begin()+4);
    return min(a,b);
}

void nine() {
    set<pair<int,int>> pairs;
    for (auto& [g,v] : classes) pairs.emplace(g[0],g[1]);
    check(pairs.size() == classes.size());
    Point a{}, b{0,16,16,16,0};
    vector<Point> words;
    map<Point,Point> reps;
    for (int i = 0; i < 36*36*36*36; ++i) {
        int m = i;
        Point x{};
        for (int j = 0; j < 4; ++j) { x[j] = m%36; m /= 36; }
        for (x[4] = 0; x[4] < 6; ++x[4]) {
            if (!compatible9(x,a) || !compatible9(x,b)) continue;
            words.push_back(x);
            reps.emplace(orbit9(x),x);
        }
    }
    check(words.size() == 86400 && reps.size() == 222);
    vector<pair<int,Point>> ordered;
    for (auto& [key,x] : reps) {
        int degree = 0;
        for (auto& y : words) degree += compatible9(x,y);
        ordered.emplace_back(degree,x);
    }
    sort(ordered.begin(),ordered.end());
    set<Point> earlier;
    Clique graph;
    for (auto& [degree,x] : ordered) {
        vector<Point> pool;
        for (auto& y : words)
            if (compatible9(x,y) && !earlier.count(orbit9(y))) pool.push_back(y);
        earlier.insert(orbit9(x));
        check(!graph.contains(pool,7,compatible9));
    }
    // A ternary [4,2,3] code at one height realizes nine.
    vector<Point> witness;
    const int label[] = {0,16,26};
    for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) {
        Point v{label[x],label[y],label[(x+y)%3],label[(x+2*y)%3],0};
        for (auto& w : witness) check(compatible9(v,w));
        witness.push_back(v);
    }
    cout << "PASS 9D. Exactly 9 sites, " << reps.size() << " third-point orbits, "
         << graph.nodes << " clique nodes." << endl;
}

struct Completion : Clique {
    const Seed& seed;
    const bool full;
    vector<Word> words;
    array<const vector<int>*,5> symbols{};
    array<Triple,5> weights{};

    explicit Completion(const Seed& s) : seed(s), full(s.size() == 4) {}

    void expand(int j, Word& word) {
        if (j == 5) { words.push_back(word); return; }
        for (int a : *symbols[j]) {
            word[j] = a;
            expand(j+1, word);
        }
    }

    void collect(int j) {
        if (j < 5) {
            for (const auto& [triple, values] : classes) {
                if (!full && triple[0]%6) continue;
                symbols[j] = &values;
                weights[j] = triple;
                collect(j+1);
            }
            return;
        }
        for (auto& x : seed) {
            int g = 0;
            for (int k = 0; k < 5; ++k) g += weights[k][x[k]];
            if (g < 72) return;
        }
        Word w;
        expand(0, w);
    }

    int test() {
        collect(0);
        vector<pair<int,Word>> orbits;
        for (const Word& x : words) if (outside(x, full) && x == canonical(x)) {
            int degree = 0;
            for (const Word& y : words) degree += compatible(x,y);
            orbits.emplace_back(degree, x);
        }
        sort(orbits.begin(), orbits.end());
        map<Word,int> rank;
        for (size_t i = 0; i < orbits.size(); ++i) rank.emplace(orbits[i].second, i);
        vector<int> order;
        for (const Word& y : words)
            order.push_back(outside(y,full) ? rank.at(canonical(y)) : int(orbits.size()));

        // Pick the first represented outside orbit. Its member can be
        // normalized by independent reflections without changing any ranks.
        for (int i = 0; i < int(orbits.size()); ++i) {
            const Word& x = orbits[i].second;
            vector<Word> pool;
            for (size_t t = 0; t < words.size(); ++t)
                if (order[t] >= i && compatible(x,words[t])) pool.push_back(words[t]);
            int need = 18-int(seed.size())-1;
            check(!contains(pool, need, compatible));
        }
        return orbits.size();
    }
};

int main() {
    setup();
    nine();
    for (int length : {4,3}) {
        auto seeds = representatives(length);
        long long orbits = 0, nodes = 0;
        #pragma omp parallel for schedule(dynamic) reduction(+:orbits,nodes)
        for (int i = 0; i < int(seeds.size()); ++i) {
            Completion job(seeds[i]);
            orbits += job.test();
            nodes += job.nodes;
        }
        cout << "PASS " << (length == 4 ? "full -> B" : "B -> ternary")
             << ", seeds " << seeds.size() << ", outside orbits " << orbits
             << ", clique nodes " << nodes << endl;
    }
}
