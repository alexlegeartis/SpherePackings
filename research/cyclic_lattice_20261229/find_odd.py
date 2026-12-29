"""Numerical search for odd integral certificates. Use check_odd.py to verify."""

import json
import sys
from itertools import combinations_with_replacement
from math import comb, exp, pi, sqrt
from pathlib import Path

import cvxpy as cp
import numpy as np

DELTA = {
    12: 729,
    13: 972,
    14: 768,
    15: 512,
    16: 256,
    17: 256,
    18: 192,
    19: 128,
    20: 64,
    21: 32,
    22: 12,
    23: 4,
}


def lag(n, k, x):
    a = np.ones((len(x), k + 1))
    a[:, 1] = 1 - 2 * x / n
    for j in range(1, k):
        a[:, j + 1] = ((2 * j + n / 2 - x) * a[:, j] - j * a[:, j - 1]) / (j + n / 2)
    return a


def rows(n, k, l):
    # Bernstein coefficients on consecutive subintervals of a ray.
    # Only for proposing coefficients. The exact test uses different intervals.
    ends = np.linspace(sqrt(l), sqrt(4 * k + 100), 6 * k + 1) ** 2
    z = ends[:-1]
    a = lag(n, k, z)
    dif = np.diff(ends)
    u = np.zeros_like(a)
    out = []
    for i in range(k + 1):
        for j in range(i, k + 1):
            u[:, j] = comb(j, i) / comb(k, i) * a[:, j - i]
        out.append(u)
        if i < k:
            a = lag(n + 2 * i + 2, k, z)
            u = np.zeros_like(a)
    # Derivative L_j^(i)/i! is binom(j,i)*(-1)^i/(n/2)_i times L_{j-i} in n+2i.
    step = np.ones(len(z))
    for i in range(k + 1):
        out[i] *= step[:, None]
        step *= -dif / (n / 2 + i)
    parts = [sum(comb(i, j) * out[j] for j in range(i + 1)) for i in range(k + 1)]
    parts.append(lag(n, k, np.geomspace(ends[-1], 3000, 40)))
    return np.vstack(parts)


def fit(n, k, s, p):
    N = 2**n - 1
    alt = (-1.0) ** np.arange(k + 1)
    f = cp.Variable(k + 1)
    g = cp.Variable(k + 1)
    B = cp.Variable(2, nonneg=True)
    cons = [alt @ f == 1, f[-1] - g[-1] >= 1e-6, g[-1] >= 1e-6]

    def upper(A, x, eps=1e-7):
        a = A / np.max(abs(A), axis=1)[:, None]
        cons.append(a @ x <= -eps)

    qlo = 3.14159**2 / s * (DELTA[n - 1] / DELTA[n] if n <= 23 else 5 if n == 28 else 4)
    upper(-rows(n, k, 4 * 3.14159**2 / s if n == 28 else 0) * alt, f)
    upper(-rows(n, k, qlo) * alt, g)
    large = np.arange(10, 120)
    tail = lag(n, k, np.geomspace(120 * s, 4000, 100))
    for i in [0, 1]:
        upper(np.r_[lag(n, k, large[i::2] * s), tail], f + (-1) ** i * g)

    def H(m):
        v = (2 * N * exp(-m * s / 2)) * lag(n, k, np.array([m * s]))[0]
        return v @ (f + (-1) ** m * g)

    cost = cp.sum(f + g) + ((N - 1) * B[0] + (N + 1) * B[1]) / (2 * N)
    cons.extend([n * H(8) <= B[0] - 1e-5, (80 * n // (81 - n)) * H(9) <= B[1] - 1e-5])
    forms = []
    if not p:
        for i in range(4, 8):
            cons.append(H(i) <= B[i % 2] - 1e-5)
    else:
        for j in range(p + 1):
            r = 4 + int(j == 0)
            a = cp.Variable((r, r), symmetric=True)
            cons.append(a >> 1e-6 * np.eye(r))
            d = np.diag([200] + [0.15] * 4 if j == 0 else [1] * r)
            forms.append(d @ a @ d)

        def K(i, j, h):
            t = (i + j - h) / (2 * sqrt(i * j))
            v = [1.0, t]
            for l in range(1, 2 * p):
                v.append(((2 * l + n - 2) * t * v[-1] - l * v[-2]) / (l + n - 2))
            return sum(c * A[i - 8, j - 8] for c, A in zip(v[::2], forms))

        cost += forms[0][0, 0] / (2 * N)
        for i in range(4, 8):
            cons.append(H(i) + forms[0][0, i - 8] + K(i, i, 0) / 2 <= B[i % 2] - 1e-5)
        for i, j in combinations_with_replacement(range(4, 8), 2):
            for h in range(i + j, 7, -2):
                cons.append(K(i, j, h) <= -1e-5)
        for i, j, h in combinations_with_replacement(range(4, 8), 3):
            if (i + j + h) % 2 == 0:
                cons.append(
                    sum(
                        K(x, y, t) + H(2 * (x + y) - t)
                        for x, y, t in [(i, j, h), (j, h, i), (h, i, j)]
                    )
                    <= -1e-5
                )
    prob = cp.Problem(cp.Minimize(cost), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    print(
        n,
        k,
        s,
        p,
        "objective",
        prob.value,
        "suggested square",
        (2 * pi / s) ** n / prob.value**2,
        flush=True,
    )

    def quant(v):
        return round(float(v) * 10**14) if np.isscalar(v) else [quant(x) for x in v]

    data = {
        "n": n,
        "s": s,
        "f": quant(f.value),
        "g": quant(g.value),
        "B": quant(B.value),
        "forms": [quant((A.value + A.value.T) * 0.5) for A in forms],
    }
    path = Path(f"candidate-odd{n}.json")
    path.write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    for dim in map(int, sys.argv[1:] or [*range(13, 24), 25, 26, 27, 28]):
        fit(dim, 45 if dim >= 27 else 23, 4 if dim <= 19 or dim == 28 else 6, 4 if dim == 13 else 0)
