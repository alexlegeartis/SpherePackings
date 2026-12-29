"""Standard library checker for the odd integral lattice argument in INTEGRAL.md."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path

from polynomial import angular, definite, laguerre, positive, scaled

# Gram determinants of even rootless lattices, Kedlaya (2026), Theorem 1.1(a).
DELTA = {
    12: 729,
    13: 972,
    14: 768,
    15: 512,
    16: 256,
    17: 256,
    18: 192,
    19: 128,
    20: 64,
    21: 32,
    22: 12,
    23: 4,
}


def atan(q, m):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(m))


PI = Q(314159, 100000)
assert 0 < PI < 16 * atan(5, 8) - 4 * atan(239, 5)


def value(p, t):
    v = 0
    for c in reversed(p):
        v = v * t + c
    return v


def dual(z, n, lo):
    q = laguerre([(-1) ** i * x for i, x in enumerate(z)], n)
    return positive(q, lo)


def upper_exp_neg(c, t):
    # Upper bound on c exp(-t), for either sign of c.
    assert 0 <= t < 100
    a = sum(t**i / factorial(i) for i in range(151))
    e = t**151 / factorial(151) / (1 - t / 152)
    return c / (a if c >= 0 else a + e)


def check(path):
    data = json.loads(Path(path).read_text())
    n, s, f, g, B, M = [data[k] for k in ("n", "s", "f", "g", "B", "forms")]
    assert all(type(x) is int for x in [n, s, *f, *g, *B])
    assert n in [*range(13, 24), 25, 26, 27, 28] and 0 < s <= 8 and len(f) == len(g) > 0
    assert len(B) == 2 and min(B) >= 0
    N = 2**n - 1
    # A nontrivial character shift has an even perpendicular section.
    threshold = DELTA[n] if n <= 23 else (1 if n == 25 else 2)
    a = PI**2 / s * (Q(DELTA[n - 1], threshold) if n <= 23 else 5 if n == 28 else 4)
    leaves = dual(f, n, 4 * PI**2 / s if n == 28 else 0) + dual(g, n, a)
    q0 = sum((-1) ** i * c for i, c in enumerate(f))
    assert q0 > 0
    P = [laguerre([x + sign * y for x, y in zip(f, g)], n) for sign in [1, -1]]
    for parity, p in enumerate(P):
        c, _d = scaled(p)
        for t in range(10 + parity, 120, 2):
            assert value(c, t * s) <= 0, (n, t)
        leaves += positive([-x for x in p], 120 * s)

    def H(t):
        return upper_exp_neg(2 * N * value(P[t % 2], s * t), Q(s * t, 2))

    # Odd and even residues are treated separately.
    assert n * H(8) <= B[0]
    assert (80 * n // (81 - n)) * H(9) <= B[1]
    total = sum(f) + sum(g) + Q((N - 1) * B[0] + (N + 1) * B[1], 2 * N)
    if M:
        assert len(M) >= 2
        for l, A in enumerate(M):
            assert len(A) == 4 + int(l == 0)
            for i, row in enumerate(A):
                assert len(row) == len(A)
                assert all(type(x) is int and x == A[j][i] for j, x in enumerate(row))
            definite(A)
        polynomials = angular(n, len(M) - 1)

        def K(i, j, h):
            t2 = Q((i + j - h) ** 2, 4 * i * j)
            return sum(value(p, t2) * A[i - 8][j - 8] for p, A in zip(polynomials, M))

        for i in range(4, 8):
            assert H(i) + M[0][0][i - 8] + K(i, i, 0) / 2 <= B[i % 2]
        for i, j in combinations_with_replacement(range(4, 8), 2):
            for h in range(i + j, 7, -2):
                assert K(i, j, h) <= 0
        for i, j, h in combinations_with_replacement(range(4, 8), 3):
            if (i + j + h) % 2 == 0:
                assert (
                    sum(
                        K(x, y, t) + H(2 * (x + y) - t)
                        for x, y, t in [(i, j, h), (j, h, i), (h, i, j)]
                    )
                    <= 0
                )
        total += Q(M[0][0][0], 2 * N)
    else:
        for i in range(4, 8):
            assert H(i) <= B[i % 2]
    assert total > 0
    floor = (2 * PI / s) ** n * (q0 / total) ** 2
    assert floor > threshold
    # The auxiliary floor is conditional on det <= DELTA[n].
    condition = "det = 2" if n == 28 else f"det <= {threshold}"
    print(f"PASS odd {n}D  rays={leaves}  {condition} implies det > {int(floor)}")
    return n


if __name__ == "__main__":
    args = sys.argv[1:]
    paths = args or sorted(Path(__file__).with_name("integral").glob("odd*.json"))
    dims = [check(path) for path in paths]
    if not args:
        assert dims == [*range(13, 24), 25, 26, 27, 28]
