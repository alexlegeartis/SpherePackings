"""Exact short-vector exclusion test for WINDOWS23.md. Requires the rank-22 replay."""

import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from check_odd import dual
from check_round import PI, prior
from polynomial import add, laguerre, positive


def test(data):
    n, s, tol, level, co, f, g, bad, near = [
        data[x] for x in ("n", "s", "tol", "level", "cos", "f", "g", "bad", "near")
    ]
    assert all(type(u) is int for u in (n, s, tol, level, co, *f, *g, bad, near))
    assert n == 23 and s > 0 and near > 0 and bad > 0 and len(f) == len(g) > 0
    a = Q(tol, 1000)
    h = Q(level, 1000)
    c = Q(co, 10000)
    assert 0 < a < Q(1, 8) and 0 < h <= prior(22) / 36
    assert 0 < c <= 1 - Q(1, 2) * (6 * Q(22, 7) * a) ** 2
    assert h * (4 + a) < 1
    checks = dual(f, n, 0) + dual(g, n, 4 * PI**2 * h / s)

    def interval(t, L, R=None, cap=0):
        pol = laguerre([-x - t * y for x, y in zip(f, g)], n)
        if cap:
            pol = add(pol, [Q(cap, 2**i * factorial(i)) for i in range(101)])
        return positive(pol, L * s, None if R is None else R * s)

    for t in (1, c):
        checks += interval(t, 4, 4 + a)
    checks += interval(-1, 4, 4 + a, near)
    for t in (1, -1):
        checks += interval(t, 4 + a, 6 - a, bad)
        checks += interval(t, 6 - a, 6 + a)
        checks += interval(t, 6 + a, 8 - a, bad)
        checks += interval(t, 8 - a)
    q = sum((-1) ** i * x for i, x in enumerate(f))
    p = sum(f) + sum(g)
    assert q > 0 and p > 0
    rhs = (2 * PI / s) ** n * q**2 / 4

    def small(m):
        return (p + 2 * m * (bad + near)) ** 2 < rhs

    assert small(0)
    u = 1
    while small(u):
        u *= 2
    l = u // 2
    while u - l > 1:
        mid = (u + l) // 2
        if small(mid):
            l = mid
        else:
            u = mid
    return tol, u, checks


if __name__ == "__main__":
    records = json.loads(Path(__file__).with_name("windows23.json").read_text())
    output = []
    for record in records:
        tol, minimum, checks = test(record)
        output.append((tol, minimum))
        print(
            f"PASS 23D tolerance {tol}/1000, at least {minimum} lines, {checks} sign subdivisions"
        )
    assert output == [(5, 1753), (10, 1401), (15, 974), (20, 452)]
