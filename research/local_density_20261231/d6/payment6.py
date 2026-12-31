"""Modified near-pair prices, with the old radial and edge derivative costs."""

import os, sys
from pathlib import Path

dd = Path(os.environ["UPSTREAM_D6"])
sys.path.insert(0, str(dd / "refined"))
import signed as si  # noqa: F401  (exported to angle6)
from core import Q, P, X, c, alpha, middle, near, nonnegative
import cliques6 as cl, paircheck


def budget(n=None):
    cs = [
        [5065543, 21277864, 41101258, 49702400, 36553490, 17124320, 0, 0, 0, 3038072],
        [7718170, 23188716, 26000600, 13817455],
        [10372184, 25132524, 21082246, 6330308],
    ]
    fs = [cl.poly(6 - j, d) for j, d in enumerate(cs)]
    c0, c1, c2 = [Q(r[0], 10**7) for r in cs]
    h0, h1, h2 = [f(1) for f in fs]
    b1, b2 = c1 * 45 - h1, c2 * 21 - h2
    B = b1 * b2 - c2 * 110
    x, z = cl.h_star / 24, Q(232, 10000) / 6
    if n is not None:
        assert n >= 3
        return n * (
            x * (B * (n * c0 - h0) - b2 * c1 * 506)
            + z * (b1 * (n * c0 - h0) - c1 * 506)
        )
    D = [2 * (x * B + z * b1), 28 * (x * b2 + z), 196 * x]
    a = Q(146, 1000)
    return sum(k * (f(t) - f(t(a))) for k, f, t in zip(D, fs, cl.ideal))


def payments():
    yield -Q(1), c(-95), P([231])
    yield c(-95), c(-91), P([51])
    yield c(-91), c(-87), P([c(440)])
    yield c(-87), c(22), P()
    for i, j, z, y in [
        (220, 250, 5, 205),
        (250, 300, 18, 690),
        (300, 350, 85, 2700),
        (350, 380, 100, 4300),
        (380, 440, 233, 0),
        (440, 480, 172, 0),
        (480, 490, 190, -15700),
        (490, 495, 31, 0),
        (495, 500, 67, -13400),
        (500, 510, 0, 1000),
    ]:
        yield Q(i, 1000), Q(j, 1000), z + y * (X - Q(i, 1000))


def check_new_prices():
    N = (Q(2), near)
    leaves = 0
    W = budget()
    nonnegative(W, Q(146, 1000), c(48))
    nonnegative(10 - W, Q(146, 1000), c(48))
    for l, r, q in payments():
        # At unchanged prices Urban's direct proof pays the larger original
        # nonedge cost. For u >= .50 the old charge and transfer are unchanged.
        if (c(-95) <= l and r <= c(22)) or l >= c(50):
            continue
        g = P() if l == -1 else W if l < c(48) else 700 * (c(50) - X)
        for k, lo, hi in [(0, Q(2), None), (180, near, middle)]:
            if k and (alpha(near, near, near) < l or alpha(Q(2), Q(2), middle) > r):
                continue
            cnt = paircheck.verify_box(
                (N, N, (l, r)), 0, 0, (g + q + Q(9, 1000) + k) / 10**6, lo, hi
            )
            print(l, r, k, cnt, flush=True)
            leaves += cnt
    print("New 6D price boxes", leaves, flush=True)


if __name__ == "__main__":
    check_new_prices()
