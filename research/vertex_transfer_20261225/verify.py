"""Exact arithmetic for the vertex transfer. The cited crop bounds are inputs."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, factorial
from functools import reduce

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def exterior(n, Q, R2, m):
    L = Q - R2
    d = [Q - F(2 * j, j + 1) for j in range(n)]
    assert 0 < L <= d[-1]
    i = [1 / x for x in d]
    b = [i[0]] + [i[j] - i[j - 1] for j in range(1, n)]
    assert all(t > 0 for t in b)
    C = [F(1)] + [F(0)] * m
    for j in range(n - 1, 0, -1):
        P = [b[j] ** k for k in range(m + 1)]
        C = [
            sum(comb(k, l) * P[k - l] * C[l] for l in range(k + 1)) / (2 * k + n - j)
            for k in range(m + 1)
        ]
    E = [
        factorial(n - 1)
        * sum(comb(k, l) * b[0] ** (k - l) * C[l] for l in range(k + 1))
        for k in range(m + 1)
    ]
    cat = [1]
    for k in range(1, m + 1):
        cat.append(sum(cat[i] * cat[k - 1 - i] for i in range(k)))
    g = [1] + [0] * m
    for _ in range(n):
        g = [sum(cat[i] * g[k - i] for i in range(k + 1)) for k in range(m + 1)]
    assert E[0] == 1
    assert all(g[k] == F(n, 2 * k + n) * comb(2 * k + n, k) for k in range(m + 1))
    return (
        (L / 2) ** n
        * sum(g[k] * (L / 4) ** k * E[k] for k in range(m + 1))
        / reduce(lambda a, b: a * b, d, F(1))
    )


def constants(n):
    b = 2 - F(2, n - 1)
    c = 2 - F(2, n)
    a = 2 - F(2, n + 1)
    Q = 2 - F(2 * (n - 2), n * (n - 1))
    H = F({5: "1.708", 6: "1.765", 7: "1.8"}[n])
    e = F({5: "1.25", 6: "1.8", 7: "2.2"}[n])
    x = 1 + e / 4
    assert 4 - x - b > 0
    M = x + (2 - x) ** 2 / (4 - x - b)
    assert a < Q < H <= M < 2
    k = (n - 1) * (1 - H / 2) * e / (n * n * (M - a))
    assert k > 0
    return b, c, a, Q, H, k


def turns(n, H):
    h = n - 1
    E = (n + 1) ** 2 * H - 2 * n * (n + 1)
    assert 0 < E < 4
    s, r = F(9, 10), F(1, 4)
    assert s * s >= 1 - F(1, h) and r * r >= (2 - F(4, h)) / h**2
    assert (1 + 4 * F(308, 1000)) ** 2 < 5
    for i in range(1024):
        l = E * i / 1024
        u = E * (i + 1) / 1024
        t = E - l
        upper = (
            F(2, h)
            + t / (2 * h)
            - l / h**2
            + (t * t / (4 * h) + u * t / h + u / (4 - u) * (s * t / 2 + r * u) ** 2) / 8
        )
        lower = (
            2
            + F(2, h)
            - u / h**2
            + min(
                -((r * u) ** 2) / (8 - 2 * u),
                t / h - (s * t + r * u) ** 2 / (8 - 2 * u),
            )
        )
        assert lower > 0 and upper < F(308, 1000) * lower, (n, i, float(upper / lower))


def small(n):
    b, c, a, Q, H, k = constants(n)
    turns(n, H)
    crop = F("1.69" if n == 5 else "1.67")
    assert b < c < crop < Q
    minS = sum((crop - 2 + F(2, j + 1)) / (H - 2 + F(2, j + 1)) for j in range(n - 1))
    assert minS > 1 and minS * (minS - 1) > F(n - 1, 4) + F(n - 2, 8)

    def A(y):
        return exterior(n, y, crop, 30) if y > crop else F(0)

    goal = F("4.45e-10" if n == 5 else "1.47e-6")
    assert A(Q) * (1 + k * (Q - a) / (H - c)) > goal
    assert b + 2 * (2 - b) ** 2 / (4 - b) == Q and (4 - b) ** 2 < 8
    B = 4 - 4 / (4 - 4 / Q)
    hi = 4 - 4 / H
    w = F(".054")
    assert B < c < hi < H
    assert min((t - B) * (H - t) for t in (c, hi)) > w * w
    cuts = [a, Q] if n == 5 else [a, F("1.722"), Q]
    loss = max((y - b) * (goal - A(x)) for x, y in zip(cuts, cuts[1:]))
    assert 2 * w * (A(H) - goal) > 4 * loss
    li = F("0.504437299023206166" if n == 5 else "0.400340550250618")
    return li * (1 - goal)


def seven():
    b, c, a, Q, H, k = constants(7)
    assert 2 * F(11, 250) * (H - Q - F(".004")) > F(3, 1008)
    ratio = (F(17, 105) - F(1, 50)) / (F(4, 35) - F(1, 50))
    assert ratio**9 < 7**2
    h = F("1.62")
    assert 7 * (1 - h / 3) > 0 and (7 * (1 - h / 3)) ** 2 > 6**2 * 4 / (9 * h)
    Fext = F("0.0002805474856")
    J = 2 * Fext / (6 * (F(17, 105) - F(1, 50)))
    slope = 1 + 2 / a**2
    assert c == 4 - 4 / a and Q - a == F(1, 84)
    credit = (h - F("1.5")) * k
    assert 0 < credit * (H - a) < F(".004")
    bonus = F("0.00000025")
    assert J * credit * (Q - a) / slope > bonus
    assert (1 - bonus / 2) ** 2 * (1 - Fext) > 1 - Fext - bonus
    return F("0.316373955") * (1 - bonus / 2)


BOUNDS = [
    (5, "0.504437298798732"),
    (6, "0.400339961750010"),
    (7, "0.316373915453256"),
]


def run():
    from pathlib import Path
    import json

    here = Path(__file__).resolve().parent
    listing = json.loads(
        (here.parent / "cohn_listing_20261225/snapshot.json").read_text()
    )["unrestricted_table"]
    with localcontext() as ctx:
        ctx.prec = 45
        for n, bound in BOUNDS:
            x = small(n) if n < 7 else seven()
            assert 0 < x < F(bound) < F(listing[str(n)][0][4])
            print(f"PASS {n}D  {D(x.numerator)/D(x.denominator)} < {bound}")


if __name__ == "__main__":
    run()
