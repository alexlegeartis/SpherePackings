"""Whole-domain verifier for lattice bounds with common output classes."""

import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import (
    _full,
    bound,
    cheb,
    conv,
    convert,
    kernel,
    plus,
    radial_tensor,
    split,
    times,
    transform,
)
from polynomial import add, definite, laguerre, mul, positive, power


def expand(f, g):
    a = [0]
    for c in f[::-1]:
        a = add(mul(a, g), [c])
    return a


def form(mat, u):
    return add(
        [0], *(mul([c], x, y) for row, x in zip(mat, u) for c, y in zip(row, u) if c and x and y)
    )


class Joint:
    def __init__(self, path):
        data = json.loads(Path(path).read_text())
        self.n = n = data["n"]
        assert type(n) is int and 3 <= n <= 48
        self.S = S = data["S"]
        self.tau = Q(data["width"], 100)
        self.z = z = data["z"]
        self.power = data["power"]
        self.pad = data["pad"]
        self.A = data["forms"]
        self.B = data["classes"]
        self.k = k = len(self.A[1])
        self.p = p = len(self.A) - 1
        self.ks = ks = data["ks"]
        self.kl = kl = len(self.B[0]) - ks - 1
        assert type(S) is int and 1 <= S <= 32 and 0 < self.tau < Q(7, 8)
        assert all(type(v) is int for v in [self.pad, self.power, data["width"], ks, *z])
        assert self.pad >= 0 and min(k, p, ks, kl, self.power) > 0 and len(self.B) == 2
        for seq, t, first in [(self.A, k, 1), (self.B, ks + kl, 1)]:
            for i, G in enumerate(seq):
                assert len(G) == t + (i == 0) * first
                assert all(len(row) == len(G) and all(type(x) is int for x in row) for row in G)
                assert all(x == G[j][i] for i, row in enumerate(G) for j, x in enumerate(row))
                if any(any(row) for row in G):
                    definite(G)
        self.occ = data.get("occupancy", [])
        if self.occ:
            assert len(self.occ) == 3 and kl >= 3
            # 8 times the coefficient vectors of 1, t, t(1-t) in T_i(2t-1).
            residual = np.array(self.B[0], dtype=object) * 64
            for vec, B in zip(([8, 0, 0], [4, 4, 0], [1, 0, -1]), self.occ):
                assert len(B) == ks + 1
                assert all(len(row) == ks + 1 and all(type(x) is int for x in row) for row in B)
                assert all(x == B[j][i] for i, row in enumerate(B) for j, x in enumerate(row))
                definite(B)
                F = np.zeros((len(residual), ks + 1), dtype=object)
                for i in range(ks):
                    F[i + 1, i] = 8
                F[1 + ks : 4 + ks, ks] = vec
                residual -= F @ np.asarray(B, dtype=object) @ F.T
            definite(residual.tolist())
        self.G = [[row[1:] for row in self.A[0][1:]]] + self.A[1:]
        self.unit = sum((-1) ** i * x for i, x in enumerate(z))
        self.P = laguerre(z, n)
        self.Hpoly = [c * S**j * 2 * (2**n - 1) for j, c in enumerate(self.P)]
        self.out = bound(n, S, z, Q(self.B[0][0][0], 2) + self.pad, self.A[0][0][0])
        self.short = cheb(ks)
        phi = [1 + 2 / self.tau, -1 / self.tau]
        self.long = [
            mul(power(phi, self.power), expand(f, [1 - 2 / self.tau, 1 / self.tau]))
            for f in cheb(kl)
        ]
        self.Ds = self.diagonal(True)
        self.Dl = self.diagonal(False)
        self.empty = self.Dl
        if self.occ:
            t = [-2 / self.tau, 1 / self.tau]
            for w, B in zip(([1], t, mul(t, phi)), self.occ):
                self.empty = add(
                    self.empty, mul([-Q(B[-1][-1], 2)], power(mul(w, self.long[0]), 2))
                )

    def diagonal(self, short):
        u = (self.short + [[]] * self.kl) if short else ([[]] * self.ks + self.long)
        a, b = self.B
        return add(
            mul([Q(1, 2)], form(a, [[1]] + u)), [-Q(a[0][0], 2)], mul([0, 0, Q(1, 8)], form(b, u))
        )

    def scalar(self):
        rays = positive(laguerre([(-1) ** j * x for j, x in enumerate(self.z)], self.n), 0)
        rays += positive([-c for c in self.P], self.S * (2 + self.tau))
        v = [mul([2, -1], t) for t in cheb(self.k)]
        G = add(
            *[mul([x], u) for x, u in zip(self.A[0][0][1:], v)],
            mul([Q(1, 2)], add(*(form(A, v) for A in self.G))),
        )

        def interval(T, l, r):
            # H(x)+T(x) <= 0. Enclose T(x)*exp(Sx/2) on [l,r].
            a = Q(self.S, 2)
            x = r * a
            d = 160
            assert x < d + 2
            e = [a**i / factorial(i) for i in range(d + 1)]
            err = (
                sum(abs(c) * r**i for i, c in enumerate(T))
                * x ** (d + 1)
                / factorial(d + 1)
                / (1 - x / (d + 2))
            )
            return positive([-c for c in add(self.Hpoly, mul(e, T), [err])], l, r)

        return (
            rays,
            interval(add(G, self.Ds, [-self.pad]), Q(1), Q(2)),
            interval(self.empty, Q(2), 2 + self.tau),
        )


def subst(p, t):
    v = {}
    for c in p[::-1]:
        v = plus(conv(v, t), {(0, 0, 0): c})
    return {i: x for i, x in v.items() if x}


def mixed(f, g, C, shift1, shift2):
    return [
        add(*(mul([C[i + shift1][j + shift2]], y) for j, y in enumerate(g))) for i in range(len(f))
    ]


def charge(r, tri):
    # First output a, second output b. The inner product before normalization is x-y.
    if tri:
        a = {(0, 0, 1): 1}
    else:
        a = {(0, 0, 0): 2, (1, 0, 1): 1, (0, 1, 1): 1, (0, 0, 1): -2}
    b = plus({(1, 0, 0): 2, (0, 1, 0): 2}, {i: -x for i, x in a.items()})
    f = r.short if tri else r.long
    g = r.long
    start = 0 if tri else r.ks

    def bilinear(C, offset):
        c = mixed(f, g, C, start + offset, r.ks + offset)
        v = {}
        for i, x in enumerate(f):
            v = plus(v, conv(subst(x, a), subst(c[i], b)))
        return v

    v = bilinear(r.B[0], 1)
    w = bilinear(r.B[1], 0)
    n = r.n
    angle = plus(
        {(2, 0, 0): n, (0, 2, 0): n, (1, 1, 0): -2 * n}, {i: -x for i, x in conv(a, b).items()}
    )
    v = plus(v, conv(w, {i: Q(x, 4 * (n - 1)) for i, x in angle.items()}))
    if tri:
        v = plus(v, subst(r.Dl, b))
    p = r.p
    return conv(v, {(p, p, p if tri else 0): 1})


def compact_controls(v):
    """Exact conversion after the last tensor addition, if every control fits."""
    if v is not None and v.dtype == object and v.max() <= 2**61 and v.min() >= -(2**61):
        # All subsequent operations are maxima and rounded half-averages.
        # The largest absolute intermediate value is at most 2**62 + 1.
        return v.astype(np.int64)
    return v


def box(a, b, base, width, tri, tau, depth=0):
    # a is used outside the support of the class term, b inside.
    x, y, z = base
    dx, dy, dz = width
    if tri:
        lo, hi = 2 * (x + y) - z - dz, 2 * (x + dx + y + dy) - z
    else:
        lo, hi = 2 + (x + y - 2) * (2 - z - dz), 2 + (x + y + dx + dy - 2) * (2 - z)
    if lo >= 2 + tau:
        b = None
    if hi <= 2 + tau:
        a = None
    if a is not None and a.max() <= 0:
        a = None
    if b is not None and b.max() <= 0:
        b = None
    if a is None and b is None:
        return 1
    if depth > 80:
        raise ValueError(f"{'triangle' if tri else 'long'} {tuple(map(float, base))}")
    a, b = compact_controls(a), compact_controls(b)
    j = depth % 3
    w = list(width)
    w[j] /= 2
    m = list(base)
    m[j] += w[j]
    l, h = split(a, j) if a is not None else (None, None)
    u, v = split(b, j) if b is not None else (None, None)
    return box(l, u, base, w, tri, tau, depth + 1) + box(h, v, m, w, tri, tau, depth + 1)


def long_test(r):
    p = r.p
    k, d = kernel(r, False)
    weighted = times(times(k, {(0, 0, 0): 2, (1, 0, 0): -1}), {(0, 0, 0): 2, (0, 1, 0): -1})
    c = charge(r, False)
    e = max(2 * p + r.k, max((max(t) for t in c), default=0))
    sizes = [convert(e, e, 1), convert(e, e, 1), convert(e, e)]
    a = transform(*_full(k, d * r.unit, e), sizes)
    tot = plus(weighted, {i: x * d for i, x in c.items()})
    b = transform(*_full(tot, d * r.unit, e), sizes)
    return box(a, b, [Q(1), Q(1), Q(0)], [Q(1)] * 3, False, r.tau)


def triangle_test(r, *, radial_degree=14):
    # A higher truncation order narrows the rigorous Chebyshev remainder.
    assert type(radial_degree) is int and 14 <= radial_degree <= 22
    p, grid, m = r.p, 8, radial_degree
    c = charge(r, True)
    e = max(3 * p, 2 * p + r.k, p + m, max((max(t) for t in c), default=0))
    assert Q(1, grid) + r.tau < 1
    sizes = [convert(e, e, 1)] * 3
    k, d = kernel(r, True)
    arr, f = _full(k, d * r.unit, e)
    A = transform(arr + arr.transpose(1, 2, 0) + arr.transpose(2, 0, 1), f, sizes)
    B = transform(*_full(c, r.unit, e), sizes)

    @lru_cache(None)
    def model(center):
        return radial_tensor(r, grid, m, center)

    def visit(a, b, h, indices):
        # x,y,z in intervals starting at 1+i/h. Only sorted indices needed.
        if h < grid:
            parts = [(a, b, ())]
            for j, i in enumerate(indices):
                new = []
                for mat, fee, seq in parts:
                    left, right = split(mat, j)
                    fl, fr = split(fee, j) if fee is not None else (None, None)
                    for x, y, t in [(left, fl, 2 * i), (right, fr, 2 * i + 1)]:
                        if not seq or t >= seq[-1]:
                            new.append((x, y, seq + (t,)))
                parts = new
            return sum(visit(x, y, h * 2, idx) for x, y, idx in parts)
        base = [1 + Q(i, grid) for i in indices]
        w = Q(1, grid)
        if 2 * (base[0] + base[1]) - base[2] - w >= 2 + r.tau:
            b = None
        # The other two larger outputs exceed the threshold since
        # their parameters are at least 3-1/grid.
        for axes in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            x, y, z = (base[i] + w / 2 for i in axes)
            u, den = model(2 * (x + y) - z)
            mat = transform(u, den, [convert(e, m, indices[i], grid, p) for i in axes])
            a = a + mat.transpose(axes.index(0), axes.index(1), axes.index(2))
        return box(a, None if b is None else a + b, base, [w] * 3, True, r.tau)

    return visit(A, B, 1, (0, 0, 0))


def main(path):
    r = Joint(path)
    print(Path(path).name, "degree", len(r.z) - 1, "n", r.n, flush=True)
    print("rays and scalar checks", r.scalar(), flush=True)
    print("long boxes", long_test(r), flush=True)
    print("triangle boxes", triangle_test(r), flush=True)
    print(f"PASS {r.n}D density <", r.out, flush=True)


if __name__ == "__main__":
    for path in sys.argv[1:] or sorted((HERE / "certificates").glob("*.json")):
        main(path)
