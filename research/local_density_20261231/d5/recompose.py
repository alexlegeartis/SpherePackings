"""Recompose inequality (2) from the supplied tangents, without using the author's checker."""

from ownrad import *
import csv
from itertools import combinations, combinations_with_replacement
from flint import ctx, arb

ctx.prec = 260
inv = [M.inv() for M in c.A]


@lru_cache(None)
def norm(key):
    v, s, r, tv = unpack(key)
    H = [c.M([a]) for a in v]
    H[0] -= c.z
    left = [h * i for h, i in zip(H, inv)]
    norm2 = sum((x * h.transpose())[0, 0] for x, h in zip(left, H))
    return H, left, norm2, (c.loss - norm2 / 2 + s) * unit, r * unit, tv * unit


@lru_cache(None)
def distsq(i, j):
    p = rows[i]["p"]
    assert p == rows[j]["p"] >= 2
    _, u, a, *_ = norm(i)
    v, _, b, *_ = norm(j)
    cross = sum((x * y.transpose())[0, 0] * poly for x, y, poly in zip(u, v, c.G))
    return ((a + b) / 2 - cross) * unit / (p * p)


# Split the initial Bernstein control polygon into equal pieces.
def lower(f, a, b, depth=5):
    d = f.degree()
    if d <= 0:
        return f[0]
    h, k = c.halves(d)
    row = c.M([c.bern(f, a, b, d)]).transpose()

    def descend(m, r):
        if not r:
            return min(m.entries())
        return min(descend(h * m, r - 1), descend(k * m, r - 1))

    return descend(row, depth)


@lru_cache(None)
def credit(i, j, mode):
    # At u>=.30 a single shared payment of 120 is available.
    cost = 120 - 60 * (int(rows[i]["half"]) + int(rows[j]["half"]))
    if mode == "none":
        return -cost
    top = t(620)
    if mode == "legal":
        a, b = [t(priced.marks[rows[l]["i"]][1]) for l in [i, j]]
        top = c.alpha(a, b)
        assert t(300) < top < t(620)
    f = distsq(i, j)
    l = max(Q(0), lower(f, Q(-1), t(300)))
    h = max(Q(0), lower(f, t(300), top))
    return min(l, h - cost)


gains = {k: Q(x) for k, x in json.loads(Path("angular-gains.json").read_text()).items()}
tests = read("tests")


def angle(n, I, kind, keys, exact):
    if not kind:
        assert n in (0, 42)
        return Q(0)
    assert 43 <= n <= 46 and len(I) < 4
    k, b, top, joint, eps, floor = tests[kind]
    assert gains[kind] > floor
    a = gains[kind] if exact else Q(floor)
    if n == 46:
        assert k == 46 and b == 0 and not joint and top == 505
    if top == 510:
        assert not joint and rows[keys[0]]["t"] == "light"
        if b == 1:
            assert I == (0, 4) and n in (43, 44) and k == n + 1
        else:
            assert b == 2 and k == n + len(I)
            assert all(rows[x]["t"] == "light" for x in keys)
            assert (n, I) in [(43, (0,)), (44, (0,)), (44, (1,)), (43, (0, 0))]
            if k == n + 2:
                a -= 110
    else:
        assert top == 505 and c.alpha(c.near, c.near) < t(505)
        if b:
            assert b in (1, 2) and all(j >= (4 if b == 1 else 7) for j in I)
        if k != n:
            assert kind == "free44" and n == 45 and k == 44 and b == 0 and not joint
            a *= Q(45, 43)
    return a if joint else a + g.base(n)


def preload(pair):
    i, j = pair
    return (i, j), {mode: credit(i, j, mode) for mode in ("printed", "legal")}


precalc = {}


def calculate(mode="printed", exact=False):
    want = {
        (n, I)
        for p in range(5)
        for I in combinations_with_replacement(range(8), p)
        for n in (range(42, 47) if p < 4 else [0])
    }
    scores = []
    used = set()
    for n, I, test, keys in ledger["policy"]:
        p = len(I)
        I = tuple(I)
        want.remove((n, I))
        assert len(keys) == max(1, p)
        used.update(keys)
        lin = Q(0)
        for l, name in enumerate(keys):
            d = rows[name]
            assert d["p"] == p and d["i"] == (I[l] if p else -1)
            assert set(I[:l] + I[l + 1 :]) <= set(d["j"])
            if p == 4:
                assert set(range(1 + min(I))) <= set(d["j"])
            if not test or tests[test][2] == 505:
                assert d["t"] != "light"
            W, r, v = norm(name)[3:]
            if n == 42:
                assert r <= 0
            if n in [0, 46]:
                assert r >= 0
            if p == 4:
                assert v >= 0
            lin += W + n * r + max(0, p - 1) * v
        lin /= len(keys)
        rad = sum(
            (
                precalc[(i, j)][mode]
                if (i, j) in precalc and mode != "none"
                else credit(i, j, mode)
            )
            for i, j in combinations(sorted(keys), 2)
        )
        ang = angle(n, I, test, keys, exact)
        scores.append((lin + rad + ang, p, n, I, test, lin, rad, ang))
    assert not want and used == set(rows)
    return sorted(scores)


V = 8 * arb.pi() ** 2 / 15
outer = Q(10**8 - 857, 10**8)


def density(w, e=outer):
    return V * e / (V * Q(13, 10) ** 5 - c.loss + w / Q(10**6))


def target(d):
    return (V * outer / d - (V * Q(13, 10) ** 5 - c.loss)) * unit


def display(d):
    return d.str(30)
