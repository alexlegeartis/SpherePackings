"""Check the exact 16D lattice kissing polynomial certificate from the paper.

Independent implementation of the formulas of J. Urban, Appendix A and
Lemmas 2-5. No HOL Light, audit files or bytecode are used.
"""

import json
from itertools import permutations
from math import comb, lcm
from pathlib import Path

import numpy as np
from sympy import QQ
from sympy.polys.rings import ring

from polynomial import definite

R, x, y, z = ring("x,y,z", QQ)
axes = (x, y, z)
one = R.one
half = one * QQ(1, 2)
N = 2160
data = json.loads(Path(__file__).with_name("urban16.json").read_text())
scalars = data["b"]
assert len(scalars) == 3 and all(type(b) is int and b > 0 for b in scalars)


def symmetric(entries, size):
    assert len(entries) == size * (size + 1) // 2 and all(type(v) is int for v in entries)
    mat = [[0] * size for _ in range(size)]
    items = iter(entries)
    for i in range(size):
        for j in range(i, size):
            mat[i][j] = mat[j][i] = next(items)
    definite(mat)
    return mat


M = [
    symmetric(row, size) for row, size in zip(data["upper_triangles"], [6, 5, 7, 5, 6], strict=True)
]


def cheb(t):
    a = [one, t]
    for j in range(2, 11):
        a.append(2 * t * a[-1] - a[-2])
    return a


at0 = cheb(R.zero)
at_half = cheb(half)
means = [(855 * a + 1024 * b + 280) * QQ(1, N - 1) for a, b in zip(at0, at_half)]


def columns(t, tag):
    a = cheb(t)
    h = int(tag)
    even = a[::2]
    odd = [v * (1 - h) for v in a[1::2]]
    u0 = [a[j] - means[j] for j in range(2, 11, 2)] + [one * (h - QQ(280, N - 1))]
    last = [4 * b - 3 * c for b, c in zip(at_half[::2], at0[::2])] if tag else even
    return (u0, odd, even + [one * h], odd, last)


def zonal(d, t, v, k):
    # v^(j/2) C_j(t/sqrt(v)), written polynomially even at v=0.
    H = [one, t]
    for j in range(1, k):
        H.append(((2 * j + d - 2) * t * H[-1] - j * v * H[-2]) * QQ(1, j + d - 2))
    return H


def K(a, b, c):
    A = columns(*a)
    B = columns(*b)
    u, v, w = a[0] * half, b[0] * half, c[0] * half
    H = zonal(15, w - u * v, (1 - u * u) * (1 - v * v), 4)
    q = R.zero
    for m, U, V, h in zip(M, A, B, H, strict=True):
        q += h * sum(
            f * sum(t * g for t, g in zip(row, V, strict=True)) for row, f in zip(m, U, strict=True)
        )
    return q


def F(a, b, c):
    return (K(a, b, c) + K(b, c, a) + K(c, a, b)) * QQ(1, 3)


def diagonal(a):
    p = zonal(16, a[0] * half, one, 6)
    return K(a, a, (2 * one, False)) + sum(
        b * (v + QQ(1, N - 1)) for b, v in zip(scalars, p[2::2], strict=True)
    )


def plain(v):
    return v, False


star = (one, True)
negative = (-one, True)
price = ((N - 2) * F(star, star, negative) + diagonal(star)) * QQ(1, N - 3)
assert price == 552129151587 * one


def cost(a, b, c):
    # Negative of 3(N-2)*C, including the contact weights.
    return -3 * (N - 2) * F(a, b, c) - sum(diagonal(u) + int(u[1]) * price for u in (a, b, c))


def make():
    G = cost(plain(x), plain(y), plain(z))
    H = G.compose(z, -z)
    J = (
        cost(star, plain(x), plain(-y))
        + cost(star, plain(x), plain(x + y))
        + cost(star, plain(y), plain(x + y))
    )
    B = (
        2 * cost(star, plain(x), plain(x - one))
        + cost(star, star, plain(x))
        + cost(star, star, plain(one - x))
    )
    E = cost(star, star, star) + 3 * cost(star, star, plain(R.zero))
    assert E == R.zero
    assert cost(star, star, negative) == -3 * (N - 2) * price
    assert all(
        f.compose([(x, y), (y, x)]) == f and f.compose([(y, z), (z, y)]) == f for f in (G, H)
    )
    assert J.compose([(x, y), (y, x)]) == J
    return [("G+", G, 3, None), ("G-", H, 3, 2), ("J", J, 2, 1), ("B", B, 1, None)]


def local(poly, point):
    # The point is stored in units of 1/2.
    dim = len(point)
    P = poly.compose([(t, t + v * half) for t, v in zip(axes, point)])
    q = [[QQ.zero] * dim for _ in range(dim)]
    norm = QQ.zero
    for inds, c in P.items():
        degree = sum(inds)
        assert degree >= 2
        if degree == 2:
            i, j = [idx for idx, m in enumerate(inds) for _ in range(m)]
            q[i][j] = q[j][i] = c if i == j else c / 2
        else:
            norm += abs(c) * QQ(1, 4096 ** (degree - 2))
    for j in range(dim):
        q[j][j] -= norm
    d = lcm(*(c.denominator for row in q for c in row))
    definite([[int(t * d) for t in row] for row in q])


def tensor(poly, dim):
    degrees = tuple(max(a[i] for a in poly) for i in range(dim))
    scale = lcm(*(c.denominator for c in poly.values()))
    v = np.zeros(tuple(m + 1 for m in degrees), dtype=object)
    for a, c in poly.items():
        assert not any(a[dim:])
        v[a[:dim]] = int(c * scale)
    # Clear one common positive denominator per axis.
    for j, m in enumerate(degrees):
        d = lcm(*(comb(m, k) for k in range(m + 1)))
        mat = np.array(
            [[comb(i, k) * (d // comb(m, k)) for k in range(m + 1)] for i in range(m + 1)],
            dtype=object,
        )
        v = np.moveaxis(v, j, 0)
        v = (mat @ v.reshape(m + 1, -1)).reshape(v.shape)
        v = np.moveaxis(v, 0, j)
    limit = max(int(v.max()), -int(v.min()))
    lower = (v * (1 << 60)) // limit
    assert lower.min() >= -(1 << 60) and lower.max() <= (1 << 60)
    return lower.astype(np.int64)


def halves(v, i):
    v = np.moveaxis(v, i, 0)
    a = np.empty_like(v)
    b = np.empty_like(v)
    for j in range(len(v)):
        a[j], b[-1 - j] = v[0], v[-1]
        # Magnitudes remain <= 2^60. No signed sum exceeds 2^61 in magnitude.
        v = (v[1:] + v[:-1]) // 2
    return np.moveaxis(a, 0, i), np.moveaxis(b, 0, i)


def verify(label, poly, dim, cut):
    centers = {3: [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)], 2: [(0, 0), (0, 1)], 1: [(1,)]}[dim]
    for pt in centers:
        local(poly, pt)
    # Ranges are dyadic integers with a common denominator.
    scale = 1 << 40
    eps = scale // 4096
    zeros = [tuple(i * (scale // 2) for i in pt) for p in centers for pt in set(permutations(p))]
    stats = [0, 0, 0, 0]

    def visit(v, lo, w, depth):
        stats[3] = max(stats[3], depth)
        if (cut is not None and sum(lo) > scale * cut) or any(
            lo[i] > lo[i + 1] + w[i + 1] for i in range(dim - 1)
        ):
            stats[0] += 1
            return
        if v.min() > 0:
            stats[1] += 1
            return
        if max(w) <= 2 * eps and any(
            all(z[i] - eps <= lo[i] and lo[i] + w[i] <= z[i] + eps for i in range(dim))
            for z in zeros
        ):
            stats[2] += 1
            return
        j = depth % dim
        assert w[j] >= 2, (label, lo, w)
        u = list(w)
        u[j] //= 2
        mid = list(lo)
        mid[j] += u[j]
        a, b = halves(v, j)
        visit(a, lo, u, depth + 1)
        visit(b, mid, u, depth + 1)

    visit(tensor(poly, dim), [0] * dim, [scale] * dim, 0)
    print(
        f"PASS {label}  outside={stats[0]}  positive={stats[1]}  local={stats[2]}  depth={stats[3]}",
        flush=True,
    )


if __name__ == "__main__":
    for item in make():
        verify(*item)
    print("PASS 5 matrices, 3 scalars, q=552129151587, E=0 and the four sign and zero tests.")
