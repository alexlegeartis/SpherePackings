"""Weighted common-neighbor bounds from a lifted moment and a tetrahedral inequality."""

import sys
from math import isqrt
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
EDGE = HERE.parent / "edge_triangles_20261230"
sys.path.insert(1, str(EDGE))
import edge

if not __debug__:
    raise RuntimeError("Proofs require assertions.")


def expand(f, z):
    out = []
    for j in range(f.degree(), 0, -1):
        a = f[j] / z[j][j]
        f -= a * z[j]
        out.append(a)
    return [f[0], *reversed(out)]


def spectral(n, h, ell, w):
    """Return G(1)/G0, G1/G0, kappa and the available variance coefficient."""
    assert n >= 3 and h > 0 and type(ell) is int and ell in (0, 1)
    assert w and all(type(x) is int for x in w)
    z = edge.basis(n + 1, 2 * len(w))
    g = sum(a * b for a, b in zip(w, z)) ** 2 * Poly([1, 1]) ** ell
    F = g * Poly([1 / (2 * h) - 1, 1])
    c = expand(F, z)
    u = expand(g, z) + [Q(0)]
    assert len(c) == len(u) >= 2 and min(c) > 0 and min(u) >= 0
    ratios = [y / x for x, y in zip(c, u)]
    k = max(ratios[1:])
    assert k == ratios[1] > 0 and ratios[0] > k
    return F(1) / c[0], c[1] / c[0], k, ratios[0] - k


S = 2**32
T = 2**72
J0 = 2**16


def coefficients(entry, b, tetra):
    M, alpha, kappa, gamma = entry
    A = int(alpha.floor())
    assert A >= 1 and type(b) is int and b > 0
    theta = Q(0)
    if tetra:
        theta = min(Q(1), gamma / (A + b * b) * min(Q(1), 2 * (1 + b) / (2 + kappa)))
        assert theta > 0
    den = A + theta * b * b
    return (
        2 * b * A * (1 - theta) / den,
        A * (b * b + theta * A) / den,
        M * (A + b * b) / den,
    )


def row(entry, hindex, b, tetra, length):
    """Round the quadratic lower and the right hand side upper."""
    B, C, M = coefficients(entry, b, tetra)
    l, r = int((B * S).floor()), int((C * S).floor())
    assert l >= 0 and r >= 0
    vals = [
        S + (l * isqrt((S * S * i) // hindex)) // S + r * i // hindex
        for i in range(length)
    ]
    return vals, int((M * J0).ceil())


def cover(rows, weights):
    """Triangular nonnegative cover, starting at the outermost layer."""
    todo = weights.copy()
    total = 0
    for j in reversed(range(len(rows))):
        q = todo[j]
        if q <= 0:
            continue
        vals, cost = rows[j]
        assert vals[0] == S
        total += q * cost
        for i in range(j):
            todo[i] -= q * vals[j - i] // S
    return total


def bounds(n, R, p, profile, stage):
    assert stage in (1, 2)
    m = profile["m"]
    assert m == 400 and (m * R).q == 1 and 1 < R < 2
    length = int(m * (R - 1))
    steps = (length + 3) // 4
    first = 3 * m // 4
    spec = {
        int(i): spectral(n, Q(int(i), m), ell, w)
        for i, (ell, w) in profile["tab"].items()
    }
    cache = {}
    caps = []
    for a, k, original, L in profile["caps"]:
        w = edge.layers(p, a, k, length)
        assert w[0] > 0
        base = [int((u * T / w[0]).ceil()) for u in w[:-1]]
        b = isqrt(n) + (1 if a else 0)
        if b not in cache:
            cache[b] = {
                ind: row(e, ind, b, stage == 2, length) for ind, e in spec.items()
            }
        table = cache[b]
        costs = []
        for i in range(steps):
            indices = range(first + 1 - i, first + 1 - i + length)
            val = cover([table[t] for t in indices], base)
            end = 1 - Q(min(length, 4 * (i + 1)), m)
            costs.append(Q(val, T * J0) * w[0] / end**L)
        C = max(costs)
        assert 0 < C
        caps.append([a, k, str(C), L])
    return caps
