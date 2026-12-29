// Verify the small constant-pitch cases by exact interval bounds.
// g++ -std=c++20 -O3 -march=native glide.cpp -o /tmp/glide
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

template <int n, int B> struct Search {
  static constexpr int N = 1 << n, U = 2880;
  static_assert(U % B == 0);
  using Set = bitset<N>;
  const int m;
  array<int, n> lo{}, hi{};
  Set heavy;
  array<Set, N> neighbors;
  vector<Set> tests;
  long long boxes = 0, splits = 0, cuts = 0;
  int calls, budget;

  // Integer Walsh transform of nonnegative weights. A valid m-point
  // code has a nonzero difference in 'necessary', by sum of squares.
  template <typename Weight> void test(Weight weight) {
    array<int, N> f{};
    for (int i = 0; i < N; i++) {
      f[i] = weight(i);
      if (f[i] < 0)
        throw logic_error("negative weight");
    }
    for (int d = 1; d < N; d *= 2)
      for (int i = 0; i < N; i++)
        if (!(d & i)) {
          int a = f[i], b = f[i + d];
          f[i] = a + b;
          f[i + d] = a - b;
        }
    Set necessary;
    for (int i = 1; i < N; i++)
      necessary[i] = f[0] + (m - 1) * f[i] >= 0;
    tests.push_back(necessary);
  }

  explicit Search(int size) : m(size) {
    hi.fill(U);
    for (unsigned i = 0; i < N; i++)
      heavy[i] = popcount(i) >= 4;
    if (m > 8)
      test([](unsigned i) { return i > 0 && i < 8; });
    if constexpr (n == 10) {
      if (m <= 8)
        return;
      test([](unsigned i) {
        int a = i & 1, b = popcount(i & 14), c = popcount(i >> 4);
        if (c == 0 && b <= 2)
          return b ? 1 : 2 * a;
        return int(!a && ((!b && c == 2) || (b == 3 && (c == 4 || c == 6))));
      });
      test([](unsigned i) {
        int a = popcount(i & 15), b = popcount(i & 112), c = popcount(i >> 7);
        constexpr int w[5][4] = {{0, 2, 0, 6},
                                 {12, 0, 0, 6},
                                 {7, 1, 3, 3},
                                 {2, 2, 6, 0},
                                 {0, 0, 6, 0}};
        return (b % 3 || c % 3) ? 0 : w[a][(2 * b + c) / 3];
      });
      for (unsigned t : {896u, 1016u}) {
        test([t](unsigned i) {
          return i == t ||
                 (has_single_bit(i & 7) && ((i & ~7u) == 0 || (i & ~7u) == t));
        });
      }
      test([](unsigned i) {
        return i > 0 && i < 32 && popcount(i & 28) % 2 == 0;
      });
      test([](unsigned i) {
        int a = popcount(i & 7), b = popcount(i >> 3);
        return (a == 0 && b == 2) || (a == 2 && (b == 0 || b == 6));
      });
      test([](unsigned i) {
        int a = popcount(i & 1), b = popcount(i & 254), c = popcount(i >> 8);
        if (a)
          return (b + c == 0) ? 6 : 0;
        return int((b == 2 && c == 1) || (b == 5 && c != 1));
      });
      test([](unsigned i) {
        int a = popcount(i & 7), t = i & ~7u;
        if (a == 0)
          return t == 536 ? 2 : int(t == 1016);
        if (a == 1)
          return t == 0 ? 3 : int(t == 536);
        return int(a == 2 && (t == 0 || t == 504));
      });
    }
  }

  // Largest squared distance to 2U Z over [a,b]. Only endpoints
  // and odd multiples of U can be maximizers.
  static int upper(int a, int b) {
    auto sq = [](int t) {
      int r = t % (2 * U);
      r = min(r, 2 * U - r);
      return r * r;
    };
    if ((a + U) / (2 * U) != (b + U) / (2 * U))
      return U * U;
    return max(sq(a), sq(b));
  }

  // Greedy coloring bounds the size of any remaining clique.
  // Exceeding the work budget always sends the box to subdivision.
  bool clique(Set pool, int need) {
    if (!need)
      return true;
    if (int(pool.count()) < need)
      return false;
    if (++calls > budget)
      return true;
    int color = 0;
    vector<int> branch;
    for (Set rest = pool; rest.any();) {
      ++color;
      Set independent = rest;
      while (independent.any()) {
        int v = independent._Find_first(); // libstdc++
        if (color >= need)
          branch.push_back(v);
        rest.reset(v);
        independent.reset(v);
        independent &= ~neighbors[v];
      }
    }
    while (!branch.empty()) {
      int v = branch.back();
      branch.pop_back();
      if (clique(pool & neighbors[v], need - 1))
        return true;
      pool.reset(v);
    }
    return false;
  }

  bool possible() {
    array<int, 2 * B> slack{};
    array<array<int, n>, 2 * B> bases;
    for (int k = 1; k * m < 2 * B; k++) {
      int h = k * m * (U / B), s = h * h - 4 * U * U;
      for (int j = 0; j < n; j++)
        s += bases[k][j] = upper(k * lo[j], k * hi[j]);
      if (s <= 0)
        return false; // zero difference, applies even for m=1
      slack[k] = s;
    }
    if (m == 1)
      return true;

    Set allowed = heavy;
    for (int k = 1; k * m < 2 * B; k++) {
      int delta[n], score[N];
      score[0] = slack[k];
      for (int j = 0; j < n; j++)
        delta[j] = upper(k * lo[j] + U, k * hi[j] + U) - bases[k][j];
      for (unsigned i = 1; i < N; i++) {
        score[i] = score[i & (i - 1)] + delta[countr_zero(i)];
        if (score[i] <= 0)
          allowed.reset(i);
      }
      if (int(allowed.count()) < m - 1)
        return false;
    }
    if (m == 2)
      return true;
    for (const Set &necessary : tests)
      if ((allowed & necessary).none()) {
        ++cuts;
        return false;
      }

    // Translate a codeword to zero, then search for the other m-1.
    for (int i = allowed._Find_first(); i < N; i = allowed._Find_next(i)) {
      neighbors[i].reset();
      for (int j = allowed._Find_first(); j < N; j = allowed._Find_next(j))
        if (allowed[i ^ j])
          neighbors[i].set(j);
    }
    budget = n == 9 ? 50000 : 1200;
    if (hi[0] - lo[0] < 10)
      budget = 200000;
    calls = 0;
    return clique(allowed, m - 1);
  }

  void visit() {
    boxes++;
    if (!possible())
      return;
    splits++;
    int l = 0;
    for (int i = 1; i < n; i++)
      if (hi[i] - lo[i] > hi[l] - lo[l])
        l = i;
    int a = lo[l], b = hi[l], mid = (a + b) / 2;
    if (b - a < 2) {
      cerr << "Unresolved n=" << n << ", m=" << m << " at";
      for (int x : lo)
        cerr << ' ' << x;
      cerr << endl;
      throw runtime_error("unresolved box");
    }
    int r = l;
    while (r < n && lo[r] == a && hi[r] == b)
      r++;
    // Cover every nondecreasing vector, including all split faces.
    for (int j = l; j <= r; j++) {
      for (int i = l; i < r; i++) {
        lo[i] = i < j ? a : mid;
        hi[i] = i < j ? mid : b;
      }
      visit();
    }
    for (int i = l; i < r; i++) {
      lo[i] = a;
      hi[i] = b;
    }
  }
  void run() {
    visit();
    cout << n + 1 << " " << m << " " << boxes << " " << splits << " " << cuts
         << endl;
  }
};

int main() {
  cout << "dimension words boxes splits Walsh_cuts" << endl;
  for (int m = 1; m <= 10; m++)
    Search<9, 20>(m).run();
  for (int m = 1; m <= 20; m++)
    Search<10, 36>(m).run();
  cout << "PASS. Every box excluded." << endl;
}
