#include <algorithm>
#include <cmath>
extern "C" double evaluate(double *x, double *L, double *out) {
  double f[3][(DEG+1)], df[3][(DEG+1)], g[3] = {}, value = 0;
  double h[3] = {1, 1, 1}, hu[3] = {}, hv[3] = {}, ht[3] = {};
  double old[3] = {}, ou[3] = {}, ov[3] = {}, ot[3] = {};
  for (int k = 0; k <= DEG; k++) {
    int n = (DEG+1) - k;
    for (int m = 0; m < 3; m++) {
      double a = 1, b = 0, c = 0, d = 0;
      std::fill_n(f[m], n, 0);
      std::fill_n(df[m], n, 0);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
          f[m][j] += a * L[i * n + j];
          df[m][j] += c * L[i * n + j];
        }
        double t = (2. * i + (DIM-2) + 2 * k) / (i + (DIM-2) + 2 * k), r = 1. - t;
        double na = t * x[m] * a + r * b, nc = t * (x[m] * c + a) + r * d;
        b = a;
        a = na;
        d = c;
        c = nc;
      }
    }
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, l = (i + 2) % 3;
      double u = x[i], v = x[j], t = x[l], a = 0, b = 0, c = 0;
      for (int z = 0; z < n; z++) {
        a += f[i][z] * f[j][z];
        b += df[i][z] * f[j][z];
        c += f[i][z] * df[j][z];
      }
      value += a * h[i];
      g[i] += b * h[i] + a * hu[i];
      g[j] += c * h[i] + a * hv[i];
      g[l] += a * ht[i];
      double r = (2. * k + (DIM-3)) / (k + (DIM-3)), s = 1 - r;
      double e = r * (t - u * v), z = s * (1 - u * u) * (1 - v * v);
      double H = e * h[i] + z * old[i],
             U = e * hu[i] + z * ou[i] - r * v * h[i] -
                 2 * u * s * (1 - v * v) * old[i],
             V = e * hv[i] + z * ov[i] - r * u * h[i] -
                 2 * v * s * (1 - u * u) * old[i],
             T = e * ht[i] + z * ot[i] + r * h[i];
      old[i] = h[i];
      ou[i] = hu[i];
      ov[i] = hv[i];
      ot[i] = ht[i];
      h[i] = H;
      hu[i] = U;
      hv[i] = V;
      ht[i] = T;
    }
    L += n * n;
  }
  for (int i = 0; i < 3; i++)
    out[i] = g[i];
  return value;
}
