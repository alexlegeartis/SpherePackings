"""Rational comparisons for finite stars in dimension six."""

from angle6 import check, free77
from mark6 import checkmark
from payment6 import Q, Path, budget, check_new_prices, c
from core import arb, comb, ctx, loss, R2
from counts6 import basic_angular, graphs, standard_joint, tangents
from itertools import combinations_with_replacement

cert = Path(__file__).resolve().parent / "certificates"
angles = [
    ("so75", 75, 1, 2500),
    ("so76", 76, 1, 2300),
    ("ro78", 78, 1, 1700),
    ("ro79", 79, 1, 2300),
    ("ro80", 80, 1, 6900),
    ("sz77", 77, 2, 56000),
    ("nb78", 78, 2, 2900),
    ("nb79", 79, 2, 3000),
    ("sz80", 80, 2, 22200),
]


def projection():
    q, r = c(48), c(51)
    assert 2 * r**2 < c(73) ** 2
    assert (7 * c(26) + 1) ** 2 < 8
    for eigen, dsq in [(c(27), Q(6)), (c(46), 3 + 6 * r)]:
        m = (3 * q) ** 2 / dsq
        z = r + 3 * (r - q) ** 2 / (2 * eigen)
        assert 2 * z < 1 + m and (z - m) / (1 - m) < c(26)
        print("residual cosine upper bound", (z - m) / (1 - m))
    assert 2 * 14 * 7 == 196
    assert all(v == budget(n) for n, v in graphs().items())


def marked():
    out = {}
    for p, k in [(1, 77), (1, 78), (1, 79), (2, 75), (3, 72), (4, 0)]:
        for i in range(4):
            g, r, t = checkmark(cert / f"m{p}_{k}_{i}.json")
            if k == 77:
                assert r <= 0
            elif k != 78:
                assert r >= 0
            if p == 4:
                assert t >= 0
            out[p, k, i] = (g, r)

    def mark(p, k, n, i):
        g, r = out[p, k, i]
        assert n == k or (n - k) * r >= 0
        return g + (n - k) * r

    return mark


def compare(mark, ang):
    table = {}
    U = tangents()

    def raw(n, m):
        return U[6][0] + (n - 78) * U[6][1] - 1200 * m

    def pairs(k):
        return Q(9, 1000) * comb(k, 2)

    def basic(k):
        return basic_angular(k) + pairs(k)

    def both(k):
        return ang[k, 2] + pairs(k) + budget(k)

    def first(k):
        return ang[k, 1] + pairs(k) + budget(k)

    # These three lower bounds follow from the full baseline replay.
    old = {77: free77(), 78: Q(2219), 79: standard_joint()}

    def free(k):
        return old[k] + pairs(k) + budget(k)

    table["m>=4"] = min(mark(4, 0, 0, i) for i in range(4))
    table["m=3 n<=71"] = raw(71, 3)
    table["m=3 n>=72"] = min(mark(3, 72, 72, i) for i in range(4)) + basic(72)
    table["m=2 n<=72"] = raw(72, 2)
    for k in (73, 74):
        table[f"m=2 n={k}"] = raw(k, 2) + basic(k)
    for k in (75, 76, 77):

        def row(i, j):
            val = (mark(2, 75, k, i) + mark(2, 75, k, j)) / 2
            # At 77 and above use an arbitrary 77-subset with no Li shell.
            if k == 77:
                return val + free(77)
            if i >= 2:
                return val + first(k)
            return val + basic(k) + budget(k)

        label = ">=77" if k == 77 else f"={k}"
        table["m=2 n" + label] = min(
            row(i, j) for i, j in combinations_with_replacement(range(4), 2)
        )
    table["m<=1 n<=73"] = raw(73, 1)
    for k in [74, 75]:
        table[f"m<=1 n={k}"] = raw(k, 1) + basic(k)
    for k in [76, 77, 78, 79, 80, 81]:
        j = max(77, min(k, 79))

        def single(i):
            val = mark(1, j, k, i)
            if k <= 77:
                return val + basic(k) + budget(k)
            if k == 81:
                return val + old[79] + budget(81) + pairs(81)
            if i >= 2:
                return val + first(k)
            return val + free(min(k, 79))

        label = ">=81" if k == 81 else f"={k}"
        table["m=1 n" + label] = min(single(i) for i in range(4))
    table["m=0 n=76"] = raw(76, 0) + basic(76)
    for k in [77, 78, 79, 80]:
        base = raw(k, 0) if k <= 78 else U[k - 72][0]
        table[f"m=0 n={k}"] = base + both(k)
    table["m=0 n>=81"] = U[8][0] + U[8][1] + free(79)
    for k, v in table.items():
        print(k, float(v))
    key = min(table, key=table.get)
    print("D6 minimum", key, float(table[key]))
    return table[key]


def endpoint(g):
    ctx.prec = 256
    V = arb.pi() ** 3 / 6
    C = R2**3 * V - loss + g / 10**6
    assert C > 0
    rho = V / C
    final = rho * (1 - Q(1627, 20 * 10**6))
    print("D6 crop only", rho)
    print("D6 with exterior", final)
    return rho, final


if __name__ == "__main__":
    projection()
    check_new_prices()
    m = marked()
    a = {
        (k, s): check(cert / (name + ".json"), k, s, Q(e, 10**6), 0)
        for name, k, s, e in angles
    }
    g = compare(m, a)
    guaranteed = Q(5847352, 1000)
    assert g > guaranteed
    crop, final = endpoint(guaranteed)
    assert crop < Q(400159281330783, 10**15)
    assert final < Q(400126728373247, 10**15)
    print("PASS D6")
