#include <bits/stdc++.h>
#include <omp.h>
// Heuristic discovery only. Any positive score needs an exact geometric check.
using namespace std;
using ll = long long;
constexpr int N = 196560, K = 8;
using Word = array<int, K>;
using Root = array<signed char, 24>;
Root V[N];
int dot(int i, int j) {
  int s = 0;
  for (int a = 0; a < 24; a++)
    s += V[i][a] * V[j][a];
  return s / 8;
}
const double TARGET[] = {0,
                         .50048977006304,
                         .332549624597782,
                         .2100363836367385,
                         .1559337388704377,
                         .08895810212922774,
                         .07508468627929688,
                         .0625,
                         .0625};
using Key = array<unsigned short, K>;
struct Hash {
  ll operator()(const Key &k) const {
    size_t h = 0;
    for (auto x : k)
      h = 1000003 * h + x;
    return h;
  }
};
struct Form {
  int i, k, d;
  int g[K][K], j[K][K];
};
struct Cand {
  Key c;
  int q;
  Word z;
};
const int MAX = 2048;
using Set = bitset<MAX>;
struct Clique {
  vector<Set> adj;
  int lim, vis = 0;
  int stk[160];
  bool expand(Set s, int need) {
    if (need <= 0)
      return true;
    if ((int)s.count() < need || ++vis > lim)
      return false;
    int color = 0;
    Set rem = s;
    int n = 0, id[MAX];
    while (rem.any()) {
      color++;
      Set t = rem;
      while (t.any()) {
        int v = t._Find_first();
        if (color >= need)
          id[n++] = v;
        rem[v] = 0;
        t[v] = 0;
        t &= ~adj[v];
      }
    }
    while (n) {
      int v = id[--n];
      stk[need - 1] = v;
      if (expand(s & adj[v], need - 1))
        return true;
      s[v] = 0;
      if (vis > lim)
        break;
    }
    return false;
  }
};
struct Scan : Form {
  mt19937 rng;
  Word embed{};
  double L[K][K], bound, ratio;
  vector<Cand> vertices;
  unordered_map<Key, int, Hash> dic;
  int missing = 0, stops = 0, invalid = 0;
  bool theoretical;
  vector<unsigned char> mark;
  vector<int> dots;
  // A collision here can only hide a missing lift, giving a weaker score.
  int flat(const Word &z) {
    int y = 0;
    for (int a = 0; a < k; a++)
      y = (y << 3) + (z[a] & 7);
    return y;
  }
  // Sample a norm-four embedding greedily, fixing the first vector.
  bool fit() {
    embed[0] = 0;
    vector<int> A(N);
    iota(A.begin(), A.end(), 0);
    for (int m = 1; m < k; m++) {
      int t = 0;
      for (int a : A)
        if (dot(a, embed[0]) == g[0][m])
          A[t++] = a;
      if (!t)
        return false;

      while (t) {
        int q = rng() % t, v = A[q];
        A[q] = A[t - 1];
        A[t - 1] = v;
        t--;
        int h = 1;
        while (h < m && dot(v, embed[h]) == g[h][m])
          h++;
        if (h == m) {
          embed[m] = v;
          break;
        }
        if (!t)
          return false;
      }
      iota(A.begin(), A.end(), 0);
    }
    mark.assign(1 << (3 * k), 0);
    for (int a = 0; a < N; a++) {
      int m = 0;
      for (int j = 0; j < k; j++)
        m = (m << 3) + (dot(a, embed[j]) & 7);
      mark[m] = 1;
    }
    return true;
  }
  Key key(const Word &z) {
    Key y{};
    for (int a = 0; a < k; a++) {
      int x = 0;
      for (int b = 0; b < k; b++)
        x += j[a][b] * z[b];
      y[a] = (x % d + d) % d;
    }
    return y;
  }
  void add(const Word &z) {
    int q = 0;
    for (int a = 0; a < k; a++)
      for (int b = 0; b < k; b++)
        q += z[a] * j[a][b] * z[b];
    if (q == 0)
      return;
    auto y = key(z);
    if (y == Key{})
      return;
    auto [it, ok] = dic.emplace(y, vertices.size());
    if (ok)
      vertices.push_back({y, q, z});
    else if (vertices[it->second].q > q)
      vertices[it->second] = {y, q, z};
  }
  // Enumerate candidate labels in a ball in the dual normal lattice.
  void dfs(Word &z, int a, double rem) {
    if (a < 0) {
      add(z);
      return;
    }
    double c = 0;
    for (int b = a + 1; b < k; b++)
      c += z[b] * L[b][a];
    double r = sqrt(max(0., rem));
    int hlo = ceil((-r - c) / L[a][a] - 1e-8),
        hhi = floor((r - c) / L[a][a] + 1e-8);
    for (int h = hlo; h <= hhi; h++) {
      z[a] = h;
      double v = c + h * L[a][a];
      dfs(z, a - 1, rem - v * v);
    }
  }
  void generate() {
    for (int a = 0; a < k; a++)
      for (int b = 0; b <= a; b++) {
        double x = double(j[a][b]) / d;
        for (int l = 0; l < b; l++)
          x -= L[a][l] * L[b][l];
        L[a][b] = a == b ? sqrt(x) : x / L[b][b];
      }
    Word z{};
    double b = bound + 1e-9;
    dic.clear();
    vertices.clear();
    dfs(z, k - 1, theoretical ? b : b + 2);
    dic.clear();
    int n = 0;
    int upper = floor((bound + 1.e-8) * d);
    for (auto p : vertices) {
      // A missing norm-four lift permits the conservative floor 6-q.
      if (!theoretical && !mark[flat(p.z)]) {
        missing++;
        p.q -= 2 * d;
        if (p.q < 0)
          p.q = 0;
      }
      if (p.q <= upper)
        vertices[n++] = p;
    }
    vertices.resize(n);
    sort(vertices.begin(), vertices.end(),
         [](auto &a, auto &b) { return a.q < b.q; });
    for (auto &p : vertices)
      dic[p.c] = p.q;
  }
  string run(int limit) {
    double best = 1 / (TARGET[k] * sqrt(d));
    if (vertices.empty() || vertices.size() >= MAX) {
      invalid = 1;
      return "";
    }
    int size = vertices.size();
    vector<vector<int>> matrix(size);
    for (int a = 0; a < size; a++) {
      matrix[a].resize(a);
      for (int b = 0; b < a; b++) {
        Key y{};
        for (int h = 0; h < k; h++) {
          int x = int(vertices[a].c[h]) - vertices[b].c[h];
          y[h] = (x < 0 ? x + d : x);
        }
        auto it = dic.find(y);
        matrix[a][b] = it == dic.end() ? INT_MAX : it->second;
      }
    }
    Clique cli;
    cli.lim = limit;
    cli.adj.resize(size);
    double fac = 1 / (TARGET[k] * sqrt(d));
    vector<int> good = {};
    int qbest = -1;

    for (int a = 0; a < size;) {
      int q = vertices[a].q;
      int b = a + 1;
      while (b < size && vertices[b].q == q)
        b++;
      double val = fac * pow(1 - .25 * q / d, (24 - k) * .5);
      // The origin is already included. Group score thresholds with
      // a common number of additional vertices needed to improve.
      int need = max(1, int(floor((max(ratio, best) + 1e-12) / val)));
      if (need >= 150)
        break;
      int end = b;
      while (end < size &&
             (need + 1) * fac *
                     pow(1 - .25 * vertices[end].q / d, (24 - k) * .5) >
                 max(ratio, best) + 1e-12)
        end++;
      if (need > end) {
        a = end;
        continue;
      }
      int qcut = vertices[end - 1].q;
      Set mask;
      for (int h = 0; h < end; h++)
        mask[h] = 1;
      for (int h = 0; h < end; h++)
        for (int l = 0; l < h; l++)
          if (matrix[h][l] <= qcut)
            cli.adj[h][l] = cli.adj[l][h] = 1;
      cli.vis = 0;
      if (cli.expand(mask, need)) {
        int m = 0;
        for (int h = 0; h < need; h++) {
          int v = cli.stk[h];
          m = max(m, vertices[v].q);
          for (int l = 0; l < h; l++) {
            int w = cli.stk[l];
            m = max(m, matrix[max(v, w)][min(v, w)]);
          }
        }
        double cur = (need + 1) * fac * pow(1 - .25 * m / d, (24 - k) * .5);
        if (cur > best) {
          best = cur;
          qbest = m;
          good.assign(cli.stk, cli.stk + need);
        }
        a = 0;
        for (auto &c : cli.adj)
          c.reset();
      } else {
        if (cli.vis > limit)
          stops++;
        a = end;
      }
    }
    ostringstream out;
    if (best >= ratio - 1e-12) {
      out << fixed << setprecision(12) << best << " " << i << " " << k << " "
          << d << " " << qbest << " " << good.size() + 1 << " ns " << missing
          << " embed";
      for (int h = 0; h < k; h++)
        out << " " << embed[h];
      out << " marks";
      for (int x : good) {
        out << " :";
        for (int h = 0; h < k; h++)
          out << " " << vertices[x].z[h];
      }
      out << "\n";
    }
    return out.str();
  }
};
int main(int argc, char **argv) {
  if (argc != 6)
    return 2;
  int k = atoi(argv[1]);
  double bound = atof(argv[2]), ratio = atof(argv[3]);
  int tries = atoi(argv[4]), limit = atoi(argv[5]);
  if (k < 1 || k > 7 || tries < 0 || limit <= 0)
    return 2;
  if (tries) {
    ifstream f("shell", ios::binary);
    if (!f.read((char *)V, sizeof(V)))
      return 2;
  }
  vector<Form> forms;
  Form a{};
  while (cin >> a.i >> a.k >> a.d) {
    for (int u = 0; u < k; u++)
      for (int v = 0; v < k; v++)
        cin >> a.g[u][v];
    for (int u = 0; u < k; u++)
      for (int v = 0; v < k; v++)
        cin >> a.j[u][v];
    if (!cin || a.k != k || a.d <= 0 || a.d >= 65536)
      return 2;
    forms.push_back(a);
  }
  int done = 0, bad = 0, stops = 0, invalid = 0, runs = 0;
#pragma omp parallel for schedule(dynamic)
  for (auto &form : forms) {
    Scan q;
    static_cast<Form &>(q) = form;
    q.rng.seed(95872 + form.i);
    q.theoretical = !tries;
    q.bound = bound;
    q.ratio = ratio;
    string out = "";
    int c = 0;
    for (int t = 0; t < max(1, tries); t++) {
      if (tries && !q.fit())
        continue;
      c++;
      q.generate();
      out += q.run(limit);
      if (q.missing == 0)
        break;
    }
#pragma omp critical
    {
      done++;
      if (!c)
        bad++;
      stops += q.stops;
      invalid += q.invalid;
      runs += c;
      if (out.size())
        cout << out << flush;
      if (done % 1000 == 0)
        cerr << "progress " << done << " of " << forms.size() << " failed "
             << bad << " cuts " << stops << endl;
    }
  }
  cerr << "end " << done << " failed " << bad << " runs " << runs << " cuts "
       << stops << " invalid " << invalid << endl;
}
