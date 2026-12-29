"""Poisson and directional projection certificates for ROUNDING.md.

Uses the preceding rank density certificates (run check.py separately)
and the published inputs in ranks 12 and 16.
"""

import json
import sys
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from check_odd import DELTA, atan, dual
from polynomial import add, laguerre, mul, positive

PI = Q(314159, 100000)
COS = Q(121, 125)
assert 0 < PI < 16 * atan(5, 8) - 4 * atan(239, 5) < 16 * atan(5, 9) - 4 * atan(239, 4) < Q(22, 7)
assert 1 - Q(1, 2) * (Q(44, 7) / 25) ** 2 > COS
assert Q(9, 100) * 10 < (1 - Q(1, 25)) ** 2
HERE = Path(__file__).parent
DIMS = [13, 14, 15, 17, 18, 19, 20, 21, 22, 23]


def prior(n):
    if n in [12, 16]:
        return DELTA[n]
    # Only the final arithmetic, not a replay of the rank n certificate.
    data = json.loads((HERE / "certificates" / f"n{n}.json").read_text())
    assert data["n"] == n
    z = data["z"]
    q = sum((-1) ** i * x for i, x in enumerate(z))
    p = sum(z) + data["prices"][0] + Q(data["forms"][0][0][0], 2 * (2**n - 1))
    assert q > 0 and p > 0
    return (8 * PI / data["S"]) ** n * (q / p) ** 2


def check(path, kind, expected=None):
    data = json.loads(Path(path).read_text())
    n, s, level, f, g, cap = [data[k] for k in ("n", "s", "level", "f", "g", "cap")]
    assert all(type(x) is int for x in [n, s, level, cap, *f, *g])
    assert n in DIMS and s > 0 and cap > 0 and f and g
    assert expected is None or n == expected
    dmin = Q(prior(n - 1), DELTA[n])
    q = sum((-1) ** i * x for i, x in enumerate(f))
    if kind == "round":
        assert len(f) == len(g) and 0 < level <= 90
        r2 = Q(level, 1000)
        assert 9 * r2 <= dmin
        count = dual(f, n, 0) + dual(g, n, 4 * PI**2 * r2 / s)

        def poly(weight):
            return laguerre([x + weight * y for x, y in zip(f, g)], n)

        for t, lo in [(1, 4), (COS, 4), (-1, 10)]:
            count += positive([-c for c in poly(t)], s * lo)
        extreme = poly(-1)
        p = sum(f) + sum(g)
    else:
        assert kind == "width" and level == 16
        lo = 4 * PI**2 * dmin / s

        def term(a, b, dual_side=False):
            def P(z, m):
                return laguerre([(-1) ** i * x for i, x in enumerate(z)] if dual_side else z, m)

            sign = -1 if dual_side else 1
            return add(P(f, n), mul([sign * a, sign * (b - Q(1, n))], P(g, n + 4)))

        count = positive(term(0, 0, True), lo) + positive(term(0, 1, True), lo)
        for a, b, start in [(0, 0, 4), (Q(4, 25) * s, 0, 4), (0, 1, 10)]:
            count += positive([-c for c in term(a, b)], s * start)
        extreme = term(0, 1)
        p = sum(f)
    # e^(t/2) is bounded below by the Taylor polynomial.
    exp = [Q(cap, 2**i * factorial(i)) for i in range(101)]
    count += positive(add(exp, [-c for c in extreme]), 4 * s, 10 * s)
    assert q > 0 and p > 0
    lower = (2 * PI / s) ** n * q**2 / DELTA[n]

    def allows(m):
        return (p + 2 * cap * m) ** 2 < lower

    assert allows(0)
    left, right = 0, 1
    while allows(right):
        left, right = right, 2 * right
    while right - left > 1:
        m = (left + right) // 2
        if allows(m):
            left = m
        else:
            right = m
    assert allows(right - 1)
    return right, count


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for path in sys.argv[2:]:
            print(path, check(path, sys.argv[1]))
    else:
        for n in DIMS:
            tests = [
                check(HERE / "rounding" / f"{kind}{n}.json", kind, n) for kind in ("round", "width")
            ]
            (a, u), (b, v) = tests
            print(f"PASS {n}D  character={a}  projection={b}  checks={u + v}  k={min(a, b)}")
