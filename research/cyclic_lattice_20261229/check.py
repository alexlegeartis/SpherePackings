"""Check an integer certificate for the lattice density bound in PROOF.md.

The optimization program is not imported. All sign decisions use integers.
NumPy provides multidimensional arrays and integer matrix products.
"""

import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt, lcm
from pathlib import Path

import numpy as np

from polynomial import (
    add,
    angular,
    definite,
    laguerre,
    mul,
    positive,
    power,
    scaled,
    shift,
)


def cheb(k):
    t = [[1], [-3, 2]]
    for _ in range(2, k):
        t.append(add(mul([-6, 4], t[-1]), mul([-1], t[-2])))
    return t[:k]


def weight(tau, h):
    # The first coefficient in our file corresponds to a=2.
    v = [2 / tau, -1 / tau]
    u = [1 - 2 / tau, 1 / tau]
    return add(*(mul([c * comb(3, j)], power(v, j), power(u, 3 - j)) for j, c in enumerate(h)))


def bound(n, S, z, B, g):
    f = sum(z) + B + Q(g, 2 * (2**n - 1))
    q = sum((-1) ** i * c for i, c in enumerate(z))
    assert q > 0 and f > 0
    sq = Q(S, 8) ** n * (f / q) ** 2
    if n % 2 == 0:
        sq /= factorial(n // 2) ** 2
    else:

        def atan(k, m):
            return sum(Q((-1) ** i, (2 * i + 1) * k ** (2 * i + 1)) for i in range(m))

        pi_lower = 16 * atan(5, 16) - 4 * atan(239, 5)
        m = (n + 1) // 2
        sq *= Q(4**m * factorial(m), factorial(2 * m)) ** 2 / pi_lower
    scale = 10**17
    ans = isqrt(sq.numerator * scale**2 // sq.denominator) + 1
    assert Q(ans, scale) ** 2 > sq and ans < scale
    return "0." + str(ans).zfill(17)


class Record:
    def __init__(self, path):
        data = json.loads(Path(path).read_text())
        n, S, width, z, b, A = [data[i] for i in ("n", "S", "width", "z", "prices", "forms")]
        assert all(type(v) is int for v in [n, S, width, *z, *b])
        assert 3 <= n <= 48 and 1 <= S <= 32 and 0 < width < 50
        assert len(b) == 7 and min(b) >= 0
        k = len(A[0]) - 1
        assert k >= 2 and len(A) >= 2
        for i, M in enumerate(A):
            assert len(M) == k + int(i == 0)
            assert all(len(row) == len(M) and all(type(x) is int for x in row) for row in M)
            assert all(x == M[j][l] for l, row in enumerate(M) for j, x in enumerate(row))
            definite(M)
        self.n, self.S, self.tau = n, S, Q(width, 100)
        self.k, self.p = k, len(A) - 1
        self.z, self.b, self.A = z, b, A
        self.out = bound(n, S, z, b[0], A[0][0][0])
        self.G = [[row[1:] for row in A[0][1:]]] + A[1:]
        self.w = weight(self.tau, b[3:])
        self.P = laguerre(z, n)
        self.Hpoly = [c * S**j * 2 * (2**n - 1) for j, c in enumerate(self.P)]
        # Work in units of sum((-1)^j z_j) in the multivariate part.
        self.unit = sum((-1) ** j * x for j, x in enumerate(z))

    def scalar(self):
        n, S, tau = self.n, self.S, self.tau
        B, d, g = self.b[:3]
        assert g > 0
        rays = positive(laguerre([(-1) ** j * c for j, c in enumerate(self.z)], n), 0)
        rays += positive([-x for x in self.P], S * (2 + tau))
        t = [mul(x, [2, -1]) for x in cheb(self.k)]
        D = add(*[mul([x], y) for x, y in zip(self.A[0][0][1:], t)])
        for i, u in enumerate(t):
            for j, v in enumerate(t):
                D = add(D, mul([Q(sum(M[i][j] for M in self.G), 2)], u, v))
        # H(s)+T(s) <= 0. Enclose T(s)*exp(S*s/2) with a polynomial.
        deg = 140
        e = [Q(S, 2) ** i / factorial(i) for i in range(deg + 1)]
        x = Q(S, 2) * (2 + tau)
        err = x ** (deg + 1) / factorial(deg + 1) / (1 - x / (deg + 2))

        def compact(T, l, r):
            v = sum(abs(c) * r**i for i, c in enumerate(T))
            return positive([-c for c in add(self.Hpoly, mul(e, T), [err * v])], l, r)

        checks = compact(mul([-d], power([1 + 2 / tau, -1 / tau], 2)), 2, 2 + tau)
        checks += compact(add(D, [-B]), 1, Q(2))
        # For larger m the prices decrease, even without any rank bound.
        m = 1
        while True:
            assert m * d - comb(m, 2) * g <= B
            if (m - 1) * g < max(self.b[3:]) or m == 1:
                checks += compact(add(D, [-B - comb(m, 2) * g], mul([m], self.w)), 2 - tau, Q(2))
            if m * g >= max([d, *self.b[3:]]):
                break
            m += 1
        return rays, checks, m


def radial_model(r, grid, degree, center):
    """Polynomial upper bound for H(center+t/(2*grid))/unit on |t|<=5.

    Approximate in x=t/5. Drop high Chebyshev coefficients, with an
    absolute remainder, then return to powers of t with integer rounding.
    """
    s = Q(r.S, 2)
    a, d = shift(r.Hpoly, center, Q(5, 2 * grid))
    d *= r.unit
    y = s * center
    # U <= exp(y) <= U+E  with positive y.
    assert 0 < y < 200
    U = sum(y**i / factorial(i) for i in range(251))
    E = y**251 / factorial(251) / (1 - y / 252)
    C = Q(5, 2 * grid) * s
    assert 0 < C < 16
    f, fd = scaled([(-C) ** j / factorial(j) for j in range(65)])
    poly = mul(a, f)
    err = Q(sum(map(abs, a)), d) * (C**65 / factorial(65) / (1 - C / 66)) / U
    # Also enclose the replacement of exp(-y) by 1/U.
    err += Q(sum(map(abs, poly)), d * fd) * E / U**2
    # x^j = sum_h binom(j,h)*T_|j-2h|(x) / 2^j.
    m = len(poly) - 1
    t = [0] * (m + 1)
    for j, c in enumerate(poly):
        for h in range(j + 1):
            t[abs(j - 2 * h)] += (c * comb(j, h)) << (m - j)
    den = U * (d * fd << m)
    err += sum(map(abs, t[degree + 1 :])) / den
    # Exact back conversion, then round in units of 2^-100.
    basis = [[1], [0, 1]]
    for i in range(2, degree + 1):
        basis.append(add(mul([0, 2], basis[-1]), mul([-1], basis[-2])))
    a = add(*(mul([c], v) for c, v in zip(t, basis)))
    unit = 1 << 100
    out = [(c * unit) // (den * 5**i) for i, c in enumerate(a)]
    out[0] += sum(5**i for i in range(len(out))) - ((-err * unit) // 1)
    return out, unit, err


# Each array axis is a polynomial variable. Entries in the power basis
# below are exact integers, with a single denominator per array.
def boxpoly(deg):
    return np.zeros((deg + 1,) * 3, dtype=object)


def conv(d, f):
    """Trivariate product with a sparse factor. Indices are triples."""
    t = {}
    for (i, j, k), a in d.items():
        for (u, v, w), b in f.items():
            pos = (i + u, j + v, k + w)
            t[pos] = t.get(pos, 0) + a * b
    return t


def times(t, f, m=1):
    for _ in range(m):
        t = conv(t, f)
    return t


def plus(a, b):
    c = a.copy()
    for i, x in b.items():
        c[i] = c.get(i, 0) + x
    return c


def to_array(t, deg):
    d = lcm(*(Q(c).denominator for c in t.values()))
    a = boxpoly(deg)
    for pos, c in t.items():
        a[pos] = int(c * d)
    return a, d


def kernel(r, tri):
    """Return one angular term after clearing denominators.

    For a triangle multiply K by (xyz)^p. For two long outputs
    multiply its untapered version by (xy)^p. The third variable
    in the second case is v with a=2+(x+y-2)*v.
    """
    k, p = r.k, r.p
    T = cheb(k)
    if tri:
        T = [mul(a, [2, -1]) for a in T]
    C = angular(r.n, p)
    diff = (
        {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): -1}
        if tri
        else {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 0): -2, (1, 0, 1): -1, (0, 1, 1): -1, (0, 0, 1): 2}
    )
    d = lcm(*(Q(c).denominator for f in C for c in f)) * 4**p
    out = {}
    h = {(0, 0, 0): 1}
    for l in range(p + 1):
        a = {}
        for i, u in enumerate(T):
            for j, v in enumerate(T):
                f = sum(C[m][l] * r.G[m][i][j] for m in range(l, p + 1))
                num = int(f * (d // 4**l))
                assert num * 4**l == d * f
                for m, x in enumerate(u):
                    for n, y in enumerate(v):
                        pos = (m + p - l, n + p - l, p if tri else 0)
                        a[pos] = a.get(pos, 0) + num * x * y
        out = plus(out, conv(a, h))
        if l < p:
            h = times(h, diff, 2)
    return out, d


@lru_cache(None)
def convert(n, m, start=0, grid=1, p=0):
    """Columns are Bernstein coefficients in degree n.

    For grid=1, column j represents (start+t)^j.
    Otherwise represent (1+(start+t)/grid)^p (2t-1)^j.
    """
    d = lcm(*(comb(n, j) for j in range(n + 1)))
    b = np.array(
        [[comb(i, j) * (d // comb(n, j)) for j in range(n + 1)] for i in range(n + 1)], dtype=object
    )
    if grid == 1:
        assert not p
        f, g = [1], [start, 1]
    else:
        f, g = power([grid + start, 1], p), [-1, 2]
    assert p + m <= n
    a = np.zeros((n + 1, m + 1), dtype=object)
    for j in range(m + 1):
        a[: len(f), j] = f
        f = mul(f, g)
    return b @ a, d * grid**p


UNIT = 1 << 43


def transform(a, d, matrices):
    for axis, (b, den) in enumerate(matrices):
        a = np.moveaxis(a, axis, 0)
        t = (b @ a.reshape(a.shape[0], -1)).reshape((len(b), *a.shape[1:]))
        a = np.moveaxis(t, 0, axis)
        d *= den
    # Signed Python integers, rounded up. Keep arbitrary precision even in subdivisions.
    assert a.dtype == object
    return -((-UNIT * a) // d)


def split(a, axis):
    """Upper rounded half-interval restriction of a Bernstein array."""
    v = np.moveaxis(a, axis, 0)
    l, r = np.empty_like(v), np.empty_like(v)
    for i in range(len(v)):
        l[i], r[-1 - i] = v[0], v[-1]
        if len(v) > 1:
            v = (v[1:] + v[:-1] + 1) // 2
    return np.moveaxis(l, 0, axis), np.moveaxis(r, 0, axis)


def check_box(a, b, base, width, kind, tau, depth=0):
    """Sign of a or a+b. b includes the optional allocation/charge.

    Base and width are exact. A triangle may omit the nonpositive
    allocation everywhere. A long pair must pass the uncharged test
    everywhere, and also the charged one when its larger output is small.
    """
    if kind == "tri" and a.max() <= 0:
        return 1
    x, y, z = base
    dx, dy, dz = width
    if kind == "tri":
        lo, hi = 2 * (x + y) - z - dz, 2 * (x + y + dx + dy) - z
        if b is not None and hi <= 2 + tau:
            a, b = a + b, None
            if a.max() <= 0:
                return 1
        if lo >= 2 + tau:
            b = None
    else:
        lo = 2 + (x + y - 2) * (2 - z - dz)
        if lo >= 2 + tau:
            b = None
        if a.max() <= 0 and (b is None or b.max() <= 0):
            return 1
    if depth > 80:
        raise ValueError(f"undecided {kind} {tuple(map(float, base))}")
    j = depth % 3
    w = list(width)
    w[j] /= 2
    mid = list(base)
    mid[j] += w[j]
    l, r = split(a, j)
    u, v = split(b, j) if b is not None else (None, None)
    return check_box(l, u, base, w, kind, tau, depth + 1) + check_box(
        r, v, mid, w, kind, tau, depth + 1
    )


def long_test(r):
    # The sign of the untapered angular part suffices if b>2+tau.
    p = r.p
    k, d = kernel(r, False)
    e = 2 * p + r.k
    sizes = [convert(e, e, 1), convert(e, e, 1), convert(e, e)]
    a = transform(*_full(k, d * r.unit, e), sizes)
    charged = times(times(k, {(0, 0, 0): 2, (1, 0, 0): -1}), {(0, 0, 0): 2, (0, 1, 0): -1})
    delta = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 0): -2}
    term = {(p, p, 0): r.b[2] * d}
    for lin in ({(0, 0, 1): 1}, {(0, 0, 0): 2, (0, 0, 1): -1}):
        factor = plus({(0, 0, 0): 1}, {m: -c / r.tau for m, c in conv(delta, lin).items()})
        term = times(term, factor, 2)
    mat, f = to_array(plus(charged, term), e)
    b = transform(mat, f * d * r.unit, sizes)
    return check_box(a, b, [Q(1), Q(1), Q(0)], [Q(1)] * 3, "long", r.tau)


def _full(k, d, e):
    arr, q = to_array(k, e)
    return arr, q * d


def radial_tensor(r, grid, m, center):
    a, d, _ = radial_model(r, grid, m, center)
    v = boxpoly(m)
    for i in range(m + 1):
        for j in range(m + 1 - i):
            for k in range(m + 1 - i - j):
                l = i + j + k
                v[i, j, k] = a[l] * comb(l, k) * comb(l - k, j) * 2 ** (i + j) * (-1) ** k
    return v, d


def triangle_test(r):
    p, grid, m = r.p, 8, 14
    e = max(3 * p, 2 * p + r.k, p + m, p + 5)
    assert Q(1, grid) + r.tau < 1
    sizes = [convert(e, e, 1)] * 3
    pol, d = kernel(r, True)
    arr, f = _full(pol, d * r.unit, e)
    A = transform(arr + arr.transpose(1, 2, 0) + arr.transpose(2, 0, 1), f, sizes)
    price = {(p, p, p + j): -c for j, c in enumerate(r.w)}
    charge = times(
        price,
        {
            (0, 0, 0): 1 + 2 / r.tau,
            (1, 0, 0): -2 / r.tau,
            (0, 1, 0): -2 / r.tau,
            (0, 0, 1): 1 / r.tau,
        },
        2,
    )
    B = transform(*_full(charge, r.unit, e), sizes)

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
        return check_box(a, b, base, [w] * 3, "tri", r.tau)

    return visit(A, B, 1, (0, 0, 0))


def main(path):
    r = Record(path)
    a, b, c = r.scalar()
    print(f"{r.n}D rays={a} intervals={b} counts={c}", flush=True)
    j = long_test(r)
    print(f"{r.n}D long boxes={j}", flush=True)
    i = triangle_test(r)
    print(f"{r.n}D triangle boxes={i}", flush=True)
    print(f"PASS n={r.n} density < {r.out}", flush=True)
    return r.n


if __name__ == "__main__":
    paths = sys.argv[1:] or sorted(Path(__file__).with_name("certificates").glob("*.json"))
    dims = [main(path) for path in paths]
    if len(sys.argv) == 1:
        assert dims == [13, 14, 15, 17, 18, 19, 20, 21, 22, 23]
