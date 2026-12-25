"""Generate a candidate from the December 12 seeds and profiles. Discovery only."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212 import search as s, verify as ver


def floats(values):
    return np.array([float(Fraction(x)) for x in values])


def reference(n):
    return json.loads((s.HERE / "certificates" / f"d{n}.json").read_text())


def maxima(n, c):
    ver.ctx.prec = 176
    t = ver.Poly([0, 1])
    g = [1, t]
    for k in range(1, len(c) - 1):
        g.append(((2 * k + n - 2) * t * g[-1] - k * g[-2]) / (k + n - 2))
    P = sum(a * b for a, b in zip(g, c))
    A = ver.arb_poly(P)
    z = [
        u.real
        for u, m in P.derivative().numer().complex_roots()
        if u.imag.contains(0) and -1 < u.real < 0.5 and A(u.real) > 0
    ]
    if P(-1) >= 0:
        z.append(ver.arb(-1))
    return [(float(t), float(A(t))) for t in z]


def repair(n, coefs):
    """Add a multiple of t^d (t - 1/2) using the Gegenbauer recurrence."""
    c = list(map(Fraction, coefs))
    bad = maxima(n, list(map(ver.rational, c)))
    if not bad:
        return c
    d = max(
        j
        for j in range(2, len(c) - 1, 2)
        if c[j] > 0 and all(c[k] > 0 for k in range(0, j, 2))
    )
    assert all(t < -0.55 for t, y in bad)
    power = [Fraction(1)]

    def mul(z):
        x = [Fraction(0)] * (len(z) + 1)
        for l, a in enumerate(z):
            x[l + 1] += a * Fraction(n - 2 + l, n - 2 + 2 * l)
            if l:
                x[l - 1] += a * Fraction(l, n - 2 + 2 * l)
        return x

    for k in range(d):
        power = mul(power)
    m = sum(
        Fraction(3 * y + 1e-6) * Fraction(-t) ** (-d) for t, y in bad
    ).limit_denominator(10000000)
    for i, a in enumerate(power):
        c[i] -= m * a / 2
    for i, a in enumerate(mul(power)):
        c[i] += m * a
    assert min(c) >= 0
    return [a / c[0] for a in c]


def optimize_cross(n, c, X, F, b, k, margin, N=58):
    """Maximize w[0] with linear cuts for each mixed triangle and angle."""
    d = len(c) - 1

    def G(y):
        return s.geg(n, d, y) * c

    def phi(y):
        return np.interp(y - 1, X, F)

    y = X[-1] * (1 - np.linspace(1, 0, N) ** 2)
    y = np.unique(np.r_[y, b, X, X[-1] * np.linspace(0, 0.42, 90)])
    i, j = np.triu_indices(len(y))
    U = 1 + y[i]
    W = 1 + y[j]
    rows = []
    for long in [1, 2]:
        T = np.maximum(1, (1 + b) / (W if long == 1 else U))
        take = (T * W < 1 + X[-1] + 1e-8) & ((T * U if long == 1 else T) < 1 + b + 1e-8)
        u, w, v = U[take], W[take], T[take]
        R = G((u + 1 - w) / 2 / np.sqrt(u)) * (1 - margin)
        S = G((w + 1 - u) / 2 / np.sqrt(w)) * np.exp(phi(v * u) - phi(v * w))[:, None]
        H = G((w + u - 1) / 2 / np.sqrt(w * u)) * np.exp(phi(v) - phi(v * w))[:, None]
        if long == 1:
            rows.extend([np.c_[S, R.sum(axis=1)], np.c_[S + H, R.sum(axis=1)]])
        else:
            rows.extend(
                [np.c_[R + S, np.zeros(len(v))], np.c_[R + S, k * k * H.sum(axis=1)]]
            )
    M = np.concatenate(rows)
    M[:, -1] += 0.000001
    mask = c > 0
    Y = np.linspace(-1, 0.5, 601)
    for j in range(12):
        L = G(Y)
        A = np.r_[M, np.c_[L, np.full(len(Y), 0.00035)]]
        V = np.maximum(1, np.max(abs(A), axis=1))
        res = linprog(
            -np.eye(1, mask.sum())[0],
            A_ub=A[:, :-1][:, mask] / V[:, None],
            b_ub=-A[:, -1] / V,
            bounds=(-k, k),
            options={"primal_feasibility_tolerance": 1e-10},
        )
        if not res.success:
            raise ValueError(res.message)
        w = np.zeros(len(c))
        w[mask] = res.x
        bad = maxima(n, list(map(ver.rational, c * w)))
        if not bad:
            return w
        Y = np.r_[Y, [v for v, a in bad]]
    raise ValueError("Angular refinement did not converge")


def radial(n, c, X, F, t, margin, split=None):
    """Reoptimize the Laguerre coefficients against the two pair caps."""

    def cap(v):
        h = np.exp(-np.interp(v - 1, X, F))
        factor = 2 - h
        if split:
            j, k, w = split
            factor = np.where(v - 1 > X[j] + 1e-10, 2 * w[0] - k * k * h, 2 - h)
        return np.where(v - 1 >= X[-1] - 1e-10, 0, h * factor / c.sum())

    z = list(map(Fraction, s.solve(n, t, cap, X, d=121, margin=margin)))
    a, f = list(map(Fraction, X)), list(map(Fraction, F))
    for i in range(2, len(f)):
        f[i] = max(
            f[i],
            f[i - 1]
            + (f[i - 1] - f[i - 2]) * (a[i] - a[i - 1]) / (a[i - 1] - a[i - 2]),
        )
    r = dict(
        dimension=n,
        s0=str(Fraction(t)),
        C=str(z.pop()),
        count_cost="0",
        gegenbauer=list(map(str, map(Fraction, c))),
        knots=list(map(str, a)),
        phi=list(map(str, f)),
        laguerre=list(map(str, z)),
    )
    if split:
        j, k, w = split
        r.update(w=list(map(str, map(Fraction, w))), k=str(Fraction(k)), split=j)
    return r


SPLIT_AT_30 = (17, 18, 19, 20, 21, 22, 23, 25, 26, 27, 28, 29, 30, 31, 33)


def low(n):
    r = reference(n)
    c, X, F = [floats(r[x]) for x in ("gegenbauer", "knots", "phi")]
    t = float(Fraction(r["s0"]))
    if n in (10, 11, 15):
        if n == 15:
            c = s.adjust(n, c, 0.21)
        c[0] += {10: 0.0000047, 11: 0.000004, 15: 0.000003}[n]
        c /= c[0]
        size, safety, margin = (85, 0.0002, 9e-9) if n == 15 else (100, 0.00012, 8e-9)
        return radial(n, *s.design(n, c, N=size, safety=safety), t, margin)
    j, k, margin = (31, 1.375, 0.009)
    if n in SPLIT_AT_30:
        j, k, margin = 30, 1.25, 0.012
    if n == 44:
        j, k, margin = 30, 1.3125, 0.022
    w = optimize_cross(n, c, X, F, X[j], k, margin)
    result = radial(n, c, X, F, t, 2e-8, (j, k, w))
    # Retain exact rational ordinates from the first profile.
    result["phi"] = r["phi"]
    return result


def seed(n):
    a = np.array(json.loads((s.HERE / "seeds.json").read_text())["48"]["c"])
    l = round(0.24 * (n - 48)) + 5
    c = np.r_[a * (n / 48) ** (np.arange(len(a)) * 0.7), np.zeros(l)]
    for _ in range(2):
        c = np.trim_zeros(s.adjust(n, c, 0.0), "b")
    return s.adjust(n, c, 1.0)


def high(n):
    t = round(0.8 * n + 5, 1)
    margin = 2e-8
    if n in (91, 93, 94):
        c = s.adjust(n, seed(92 if n == 91 else 95), 0.0)
        if n != 93:
            c = s.adjust(n, c, 1.2 if n == 91 else 1.0)
        if n == 91:
            t = round(0.8 * n + 5 + 0.62, 2)
        margin = 4e-8 if n == 93 else 3e-8
    else:
        c = seed(n)
    r = radial(n, *s.design(n, c), t, margin)
    orig = list(map(Fraction, c))
    a = orig.copy()
    a[0] -= Fraction({89: 1, 90: 1, 91: 2, 93: 10, 94: 2}.get(n, 0), 100000)
    fixed = repair(n, [x / a[0] for x in a])
    r["gegenbauer"] = list(map(str, fixed))
    r["C"] = str(Fraction(r["C"]) * sum(fixed) / sum(orig))
    return r


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    n = args.dimension
    if not 10 <= n <= 96 or n in (16, 24, 51):
        parser.error("Choose a dimension from results.json")
    candidate = low(n) if n <= 48 else high(n)
    with args.output.open("x") as out:
        out.write(json.dumps(candidate, indent=2) + "\n")
