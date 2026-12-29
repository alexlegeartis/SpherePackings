"""Exact replay of Kummer, Zenodo 25582916, pages 1–3. Requires SymPy and NumPy."""

from fractions import Fraction
from pathlib import Path
import itertools
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "lattice_lower_49_96_20261122")
)
from verify_catalog import pi_floor, float_floor, ball_squared

import numpy as np
import sympy as sp

C = [
    59927040000,
    5166572544000,
    398356059212800,
    -1409424614282240,
    1253948831025984,
    -175447854129408,
    -418550683087584,
    306399773291136,
    -56314890851052,
    -29089836890784,
    17846598221484,
    -3212271638288,
    90099193393,
]
D = [
    518400,
    -9388800,
    51860320,
    -77972400,
    -11345303,
    126505736,
    -73096898,
    -51977488,
    52689685,
    6605432,
    -7033484,
    -43248,
    484,
]


# fmt: off
H = np.array([
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 4, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 4, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 4, 0, 2, 2, 4, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 4, 0, 2, 0, 0, 0, 0, 2, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 4, -2, 0, 2, 4, -2, 0, 2, 2, 0, 0, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 2, 0, 4, 0, 0, 0, 2, 2, 0, 2, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0],
    [1, 4, -2, 2, 0, 4, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 2, 4, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 2, 2, 4, -2, 0, 2, 0, 2, 0, 0, 0, 0, 0, 2, 0, 4, 0, 0, 0, 0, 0],
    [1, 0, 2, 2, 2, 0, 2, 0, 0, 2, 2, 0, 0, 0, 0, 0, 2, 0, 0, 4, 0, 0, 0, 0],
    [1, 4, 0, 2, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 4, 0, 0, 0],
    [1, 4, 0, 0, 0, 0, 2, 0, 0, 2, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 0, 4, 0, 0],
    [1, 4, -2, 0, 2, 4, 0, 0, 0, 0, 2, 0, 2, 0, 0, 0, 2, 0, 0, 0, 0, 0, 4, 0],
    [5, 0, 2, 0, 0, 4, -2, 4, 2, 2, 2, 4, 2, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 8],
])
# fmt: on
def reps():
    T = [np.zeros(24, dtype=int)]
    for v in H.T:
        if not any(v % 4):
            continue
        if any(not any((v - u) % 4) for u in T):
            continue
        T = T + [u + v for u in T]
        if any((v * 2) % 4) and not any(not any((2 * v - u) % 4) for u in T):
            T = T + [u + 2 * v for u in T]
    return np.array(T) % 8


T = reps()


def doubled_coordinates():
    """In each row, coefficients of (1,c,d,z,A,B,h), without rounding."""
    one, c, d, z, A, B, h = np.eye(7, dtype=np.int64)
    zero = 0 * one
    X = []
    for i, j, k in itertools.product(range(2), repeat=3):
        s = j + k
        a, b, e, f = (
            i * (one - 2 * c),
            i * (one + 2 * c),
            i * (one + 4 * c),
            i * (one - 4 * c),
        )
        r = 2 * (k - j) * z
        u = 2 * (i - 2 * (i * min(1, s) + (1 - i) * j * k)) * d
        v = 2 * (2 * min(1, s) + i - 2 * i * min(1, s) + 2 * i * j * k) * d
        x = [
            zero,
            4 * j * one,
            zero,
            zero,
            2 * i * one,
            (2 * i + 4 * k) * one,
            2 * i * one,
            (2 * i + 4 * s) * one,
            a,
            a + 2 * d * s,
            a + 2 * d * s,
            a + 4 * j * one,
            b,
            b + 4 * s * one - 2 * d * s,
            b - 2 * d * s,
            b + 4 * k * one,
        ]
        x += [
            e + u + r,
            f + 4 * (s - i) * one + v + r,
            e + 4 * (k - i) * one - v + r,
            f - u + r,
            f + 4 * j * one - u + r,
            f + 4 * (j - i) * one + v + r,
            e + 4 * (s - i) * one - v + r,
            e + 4 * k * one + u + r,
            -4 * i * one + 2 * (k - j) * A,
            2 * i * h - 2 * s * B,
        ]
        X.append(x)
    X.append([8 * one] + [zero] * 23 + [8 * one, zero])
    X.append(
        [zero] * 4
        + [4 * one] * 4
        + [2 * one - 4 * c] * 4
        + [2 * one + 4 * c] * 4
        + [
            2 * one + 8 * c,
            -6 * one - 8 * c,
            -6 * one + 8 * c,
            2 * one - 8 * c,
            2 * one - 8 * c,
            -6 * one - 8 * c,
            -6 * one + 8 * c,
            2 * one + 8 * c,
            -8 * one,
            4 * h,
        ]
    )
    return np.array(X)


# Recover the common real root from the two contact equations.
a, l = sp.symbols("c d")
hh = 12 - 40 * a * a - 8 * l * l
bb = 1 - 3 * a + 5 * l / 2 + 2 * l * l - 20 * a * l
zz = l * l + a / 2 - 3 * l / 4
aa = sp.Rational(1, 2) - 3 * a / 2 + l / 4 + l * l
f = sp.expand(aa**2 + 8 * zz**2 - 16 * zz + 8 * l**2)
g = sp.expand(bb**2 - hh * 12 * (l - l**2))
F = sp.Poly.from_list(D, l)
G = sp.Poly.from_list(C, a)
assert sp.resultant(f, g, a) == F.as_expr()
assert sp.resultant(f, g, l) == G.as_expr()
rel = sp.Poly(sp.subresultants(f, g, a)[-2], a)
assert rel.degree() == 1
ca = -rel.nth(0) / rel.nth(1)
for expr in (f, g):
    num, den = sp.fraction(sp.cancel(sp.together(expr.subs(a, ca))))
    assert sp.rem(num, F.as_expr(), l) == 0
    assert sp.gcd(den, F.as_expr(), l) == 1
dd = next(
    intv for intv, mul in sp.intervals(F, eps=sp.Rational(1, 10**32)) if intv[0] > 0
)
assert F.count_roots(0, dd[1]) == 1


def interval(expr):
    if expr.is_Number:
        return expr, expr
    if expr == l:
        return dd
    if expr.is_Add:
        terms = [interval(e) for e in expr.args]
        return tuple(sum(v) for v in zip(*terms))
    if expr.is_Mul:
        x = (1, 1)
        for part in expr.args:
            y = interval(part)
            vals = [u * v for u in x for v in y]
            x = min(vals), max(vals)
        return x
    if expr.is_Pow:
        base, powr = expr.args
        x, y = interval(base)
        assert x > 0
        if powr.is_Integer:
            return (x**powr, y**powr) if powr > 0 else (y**powr, x**powr)
        assert abs(powr) == sp.Rational(1, 2)
        k = 10**30
        u = sp.Rational(sp.floor(k * sp.sqrt(x)), k)
        v = sp.Rational(sp.ceiling(k * sp.sqrt(y)), k)
        assert u * u <= x <= y <= v * v
        return (u, v) if powr > 0 else (1 / v, 1 / u)
    raise ValueError(expr)


c0, c1 = interval(ca)
assert 0 < c0 < c1 and G.count_roots(0, c1) == 1 and G.count_roots(c0, c1) == 1
params = [sp.Integer(1), a, l, zz, aa, bb / sp.sqrt(hh), sp.sqrt(hh)]
scale = 10**7
bounds = [interval(t.subs(a, ca)) for t in params]


def grid(pair):
    x, y = pair
    k = int(sp.floor(x * scale))
    assert k <= x * scale <= y * scale <= k + 1
    return k


values = np.array([grid(x) for x in bounds], dtype=np.int64)
print("c,d,z,A,B,h on 1e-7 grid", values[1:])
assert (
    34500000 < values[6] < 34600000
    and 2600000 < values[5] < 2700000
    and 4500000 < values[4] < 4600000
)
lower = 578481961128931346848716
assert lower < 2 * 10**24 / bounds[6][1] <= 2 * 10**24 / bounds[6][0] < lower + 1
print("Center density rounded down", f"0.{lower}")
occupied = float_floor(Fraction(lower, 10**24) ** 2 * ball_squared(26, pi_floor()), 22)
assert occupied == "2.697477615603716753412e-4"
print("Occupied density rounded down", occupied)
# 4D_24 is contained in H and has index 2048 there.
n = sp.Matrix(H)
assert abs(n.det()) == 2**38
assert all(
    t.is_Integer
    for t in n.inv() * (4 * (sp.eye(24) + sp.ones(24, 1) * sp.eye(24)[23, :]).T)
)
assert len(T) == len(set(map(tuple, T % 4))) == 2048
L = doubled_coordinates()
assert L.shape == (10, 26, 7)
assert np.all(T[0] == 0)
# Doubled affine coordinates; every summand has error bounded by the l1 norm of its coefficients.
# Sums of 24 squares of size <= (4*scale)^2, two <= (12*scale)^2,
# and one parity correction <= (8*scale)^2 fit in signed int64.
assert (24 * 4**2 + 2 * 12**2 + 8**2) * scale**2 < 2**63
contact_types = set()
checks = 0
for i, j in [(0, 0), *itertools.combinations(range(8), 2)]:
    for t in range(-1, 2):
        for s in range(-3, 4):
            A0 = L[j] - L[i] + s * L[8] + t * L[9]
            assert np.sum(abs(A0[:, 1:]), axis=1).max() <= 50
            x = A0 @ values
            if max(abs(x[24:])) > 12 * scale:
                continue
            M = 8 * scale
            u = x[None, :24] + T * (2 * scale)
            n = (u + M // 2) // M
            w = u - M * n
            edges = np.where(np.abs(w) >= M // 2 - 100)
            assert np.all(A0[edges[1], 1:] == 0)
            fix = n.sum(axis=1) % 2 == 1
            r = abs(w).argmax(axis=1)
            v = w[np.arange(len(w)), r]
            dist = (
                (w * w).sum(axis=1) + x[24:] @ x[24:] + fix * (M * M - 2 * M * abs(v))
            )
            if i == j and s == t == 0:
                dist[0] = 32 * (2 * scale) ** 2
            # A squared distance at most 32 has grid length <= sqrt(32)+sqrt(26)*50/(2*scale).
            idx = np.where(dist <= (32 * (2 * scale) ** 2 + 4000 * (2 * scale)))[0]
            checks += len(T)
            for k in idx:
                if i == j and s == t == 0 and k == 0:
                    continue
                Z = A0.copy()
                Z[:24, 0] += 2 * T[k] - 8 * n[k]
                if fix[k]:
                    # An odd rounding sum needs one sign change along a largest residual.
                    # If grid errors could change the maximizing index, verify a true tie.
                    e = r[k]
                    sign = 1 if v[k] >= 0 else -1
                    for p in np.where(abs(w[k]) >= abs(v[k]) - 100)[0]:
                        assert np.array_equal(Z[p], Z[e]) or np.array_equal(Z[p], -Z[e])
                    assert abs(v[k]) > 50 or not any(Z[e, 1:])
                    Z[e, 0] -= 8 * sign
                contact_types.add(tuple((Z.T @ Z).ravel()))
print("classes checked", checks, "quadratic forms at contact", len(contact_types))
assert checks == 301056 and len(contact_types) == 7
for form in sorted(contact_types):
    q = (sp.Matrix(params).T * sp.Matrix(7, 7, form) * sp.Matrix(params))[0] / 4 - 32
    num, den = sp.fraction(sp.cancel(sp.together(sp.cancel(sp.expand(q)).subs(a, ca))))
    assert sp.rem(num, F.as_expr(), l) == 0 and sp.gcd(den, F.as_expr(), l) == 1
print("verified minimum squared distance 32 and covolume 2^41 h")
