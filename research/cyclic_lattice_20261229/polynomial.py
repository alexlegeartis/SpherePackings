"""Exact polynomial and matrix arithmetic for the certificate checkers."""

import itertools
from fractions import Fraction as Q
from math import comb, factorial, gcd, lcm

if not __debug__:
    raise RuntimeError("The checker requires assertions")


# Univariate coefficient arrays, low order first.
def add(*ps):
    a = [0] * max(map(len, ps))
    for p in ps:
        for i, t in enumerate(p):
            a[i] += t
    return a


def mul(*ps):
    a = [1]
    for p in ps:
        b = [0] * (len(a) + len(p) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(p):
                    b[i + j] += x * y
        a = b
    return a


def power(p, e):
    return mul(*([p] * e))


def scaled(p):
    d = lcm(*(Q(c).denominator for c in p))
    return [int(c * d) for c in p], d


def shift(p, a, h=1):
    """Numerators and denominator of p(a+h*x)."""
    A, H = Q(a), Q(h)
    v, d = scaled(p)
    # Horner translation, using a common denominator for A and H.
    t = lcm(A.denominator, H.denominator)
    u, w = int(t * A), int(t * H)
    q, den = [v[-1]], 1
    for c in reversed(v[:-1]):
        den *= t
        q = [u * q[0] + c * den] + [u * x + w * y for y, x in itertools.pairwise(q)] + [w * q[-1]]
    return q, den * d


def prove_bern(v, depth=0):
    """Nonnegativity on [0,1] by exact de Casteljau subdivisions."""
    if min(v) >= 0:
        return 1
    assert v[0] >= 0 and v[-1] >= 0 and depth < 70, ("interval", depth)
    a, b = [], []
    while v:
        a.append(v[0] << (len(v) - 1))
        b.append(v[-1] << (len(v) - 1))
        v = [x + y for x, y in itertools.pairwise(v)]
    return prove_bern(a, depth + 1) + prove_bern(b[::-1], depth + 1)


def positive(p, a, b=None):
    if b is None:
        # x = a + t/(1-t), multiply by (1-t)^degree.
        c, _ = shift(p, a)
        n = len(c) - 1
        return prove_bern([x * (factorial(n) // comb(n, i)) for i, x in enumerate(c)])
    c, _ = shift(p, a, b - a)
    n = len(c) - 1
    d = factorial(n)
    v = [x * (d // comb(n, i)) for i, x in enumerate(c)]
    return prove_bern([sum(comb(i, j) * v[j] for j in range(i + 1)) for i in range(n + 1)])


def definite(A):
    a = A
    while a:
        assert a[0][0] > 0, "not positive definite"
        a = [[a[0][0] * x - row[0] * y for x, y in zip(row[1:], a[0][1:])] for row in a[1:]]
        if a:
            d = gcd(*(abs(x) for r in a for x in r))
            assert d
            a = [[x // d for x in row] for row in a]


def laguerre(z, n):
    term = Q(1)
    p = []
    for j in range(len(z)):
        p.append(term * sum(comb(i, j) * z[i] for i in range(j, len(z))))
        term *= Q(-2, n + 2 * j)
    return p


def angular(n, p):
    # Return coefficients on t^(2i) of the normalized Gegenbauer polynomials.
    a = [[1], [0, 1]]
    for j in range(1, 2 * p):
        a.append(add(mul([0, Q(2 * j + n - 2, j + n - 2)], a[-1]), mul([Q(-j, j + n - 2)], a[-2])))
    return [row[::2] for row in a[::2]]
