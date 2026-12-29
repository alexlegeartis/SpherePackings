"""Finite dual lower bounds for the scalar choice of pole in 26D."""

from math import comb

from flint import fmpq as Q
from weighted_stars_20261225 import moments


def tail(n, x, m):
    """E[(x^2 + (1-x^2) Z^2)^m], with Z a coordinate in dimension n-1."""
    y = Q(1)
    result = Q(0)
    for k in range(m + 1):
        result += comb(m, k) * (x * x) ** (m - k) * (1 - x * x) ** k * y
        y *= Q(2 * k + 1, n - 1 + 2 * k)
    return result


def scalar_lower(h, rows, P, cut, credit):
    n = h["dim"]
    assert n == 26 and credit >= 0
    data = [(Q(x), Q(y)) for x, y in rows]
    assert all(-1 < x <= Q(1, 2) and y > 0 for x, y in data)

    def integral(p):
        return sum(y * p(x) for x, y in data)

    # Every nonconstant harmonic has nonnegative reduced cost. This
    # covers positive odd powers too, by the spherical addition theorem.
    m = 54
    for g in moments.basis(n, 2 * m - 1, True)[1:]:
        assert 1 + integral(g) > 0
    assert integral(lambda x: tail(n, x, m)) < 1

    b, D, G, Y = moments.radial_diagonal(h)
    y1 = [v(1) for v in Y]
    H = moments.dot(y1, [moments.dot(row, Y) for row in G])
    mass = sum(y for x, y in data)
    assert H(1) > 0 and integral(D) > b * mass**2 + integral(H) ** 2 / H(1)
    return 1 + mass + credit * sum(y * P(x) for x, y in data if x < cut)
