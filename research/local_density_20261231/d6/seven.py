"""Dimension seven. Extra bounds on the degree-zero energy at each anchor."""

import os, sys
from pathlib import Path

sys.path.insert(0, os.environ["UPSTREAM_D7"])
from localized_verify import (
    Q,
    Mat,
    arb,
    ctx,
    comb,
    json,
    As,
    Bs,
    Ms,
    ad,
    cheby,
    col,
    here,
    dot,
    mq,
    check_data,
    certificates,
    localverify,
    positive_definite,
    unpack,
    E0,
    spot,
    prices,
    theta,
    p,
    breaks,
    R2,
    L,
    G,
    ultras,
    z,
    X,
)
from linear import intercept
from qcheck import qs
import radial

unit = 10**6
witness = Path(__file__).resolve().parent / "certificates" / "seven.json"


def pick(indices, size):
    return Mat([[int(i == j) for j in range(size)] for i in indices])


def basis(fs, d):
    assert all(f.degree() < d for f in fs)
    return Mat([[f[i] for i in range(d)] for f in fs])


def form(i, name):
    # First form the quadratic 6E = r'Br + 2h'r + k on nested moments.
    n = len(Bs[i])
    B = unit * Bs[i][0]
    h = unit * col(ad[i][:-1])
    k = unit * ad[i][-1]
    if name and i in (0, 2):
        H = unpack(name + str(i) + ".json")[0][0]
        T = basis(cheby(6), n) * basis(L[:n], n).inv()
        B += T.transpose() * H * T
    if i == 0:
        assert n == 11
        S = Ms[0]
        A = unit * Mat([[S[i, j] for j in range(7)] for i in range(7)])
        v = unit * col([S[i, 7] for i in range(7)])
        if name == "local":
            A += mq(json.loads((here / "localized.json").read_bytes())[0]) / 10**12
        # The localized features omit the anchor. Share their first 3 entries.
        T = pick(range(11), 15)
        U = pick([0, 1, 2, 11, 12, 13, 14], 15)
        d = col([1, 1, 1, 0, 0, 0, 0])
        B = T.transpose() * B * T + U.transpose() * A * U
        h = T.transpose() * h + U.transpose() * (v - A * d)
        k += unit * S[7, 7] + (d.transpose() * (A * d - 2 * v))[0, 0]
    positive_definite(B)
    V = B.inv()
    m = -V * h
    base = (k + (h.transpose() * m)[0, 0]) / 6
    assert base > 0
    return base, m, V


def energy(data, w=None):
    # Subtract w'r/3. Minimize at fixed first coordinate, then sum over anchors.
    b, m, V = data
    if w is not None:
        b -= (w.transpose() * (2 * m + V * w))[0, 0] / 6
        m = m + V * w
    return lambda n: n * (b + (m[0, 0] - n) ** 2 / (6 * V[0, 0]))


def harmonic(i, data, y):
    # The subtracted linear form sums to a nonnegative spherical energy.
    n = len(Bs[i])
    assert len(y) == n - 1 and min(y) >= 0
    K = basis(G[1:n], n) * basis(L[:n], n).inv()
    w = K.transpose() * col(y)
    return energy(data, col(w.entries() + [0] * (data[1].nrows() - n)))


def extra(data, cap, a, g):
    # Bound one linear form using a pair polynomial and the unspent prices.
    assert 71 <= cap <= 144 and len(a) == 15 and len(g) == 27 and min(g[1:]) >= 0
    bound = sum(x * y for x, y in zip(g, ultras(7, len(g) - 1)))
    cuts = E0 + [Q(5025, 10000)]
    assert cuts[0] == -1 and cuts[-2] == Q(1, 2) and cuts[-1] >= 1 - 2 / breaks[1] ** 2
    assert prices[0] > 0
    coeff = qs()
    for j, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
        feats = L[:11] + spot(j)[3:]
        assert len(feats) == len(a)
        P = 2 * sum(u * v for u, v in zip(a, feats)) / 3 - bound
        if j < 6:
            P += Q(144 - cap, 142) * coeff[j]
        if j == 7:
            P += unit * prices[0] * (144 - cap) * (X - Q(1, 2))
        radial.positive(P(lo + (hi - lo) * X))
    value = energy(data, col(a))
    diag = sum(a[:11]) / 3 - sum(g[1:]) / 2
    return lambda n: value(n) + n * diag + comb(n, 2) * g[0]


def corrected(name, F, limits, d):
    assert name in ("nested", "local") and len(d["y"]) == 3
    slopes = [Q(x) for x in d["s"]]
    coeff = [Q(x) for x in d["c"]]
    assert len(slopes) == 3 and len(coeff) == 14
    for j in range(4):
        radial.charge(j, coeff, sum(slopes[j:], Q(0)))
    C = unit * (theta - dot([u - v for u, v in zip(z, coeff)], As[0].inv()) / 2)
    mins = []
    for i, ns in enumerate(limits):
        data = form(i, name)
        h = harmonic(i, data, list(map(Q, d["y"][i])))
        opts = [(max(ns), h)]
        if i == 0 and name == "local":
            for cap, a, g in d["lp"]:
                opts.append((cap, extra(data, cap, list(map(Q, a)), list(map(Q, g)))))

        def bonus(n):
            if i == 0 and n < 2:
                return Q(0)
            return max(f(n) for cap, f in opts if n <= cap)

        mins.append(min((F[i][n] - slopes[i] * n + bonus(n), n) for n in ns))
    val = C + sum(x for x, n in mins)
    print(name, "gain", float(val), "separate minimizers", [n for x, n in mins])
    return val


def compare():
    check_data()
    w = radial.floors()
    E = [energy(form(i, "")) for i in range(3)]
    uniform0 = Q(108, 10**5)
    uniform1 = Q(133, 10**5)

    def uniform(k, n):
        return uniform1 * comb(n, 3) - (uniform1 - uniform0) * comb(k, 3)

    # Low: keep the unmodified anchor energies beyond the prices in the line.
    C = intercept(250, w)

    def diff(i, n):
        return E[i](n) - w[i] * n

    prefix = []
    for k in range(132):
        u = diff(0, k) - (uniform1 - uniform0) * comb(k, 3)
        prefix.append(min(u, prefix[-1]) if k else u)
    low = min(
        (
            C
            - 250 * n
            + uniform1 * comb(n, 3)
            + diff(2, n)
            + min(prefix[j] + diff(1, j) for j in range(n + 1)),
            n,
        )
        for n in range(132)
    )
    high = min(
        (uniform(k, n) + E[2](n), n)
        for k, start in [(70, 186), (144, 191)]
        for n in range(start, 415)
    )
    print("low", float(low[0]), low[1], "high", float(high[0]), high[1])
    d = json.loads(witness.read_text())
    few = corrected(
        "nested",
        certificates()[0],
        (range(71), range(186), range(132, 186)),
        d["nested"],
    )
    many = corrected(
        "local",
        localverify()[0],
        (range(71, 145), range(191), range(132, 191)),
        d["local"],
    )
    return min(low[0], high[0], few, many)


def endpoint(g):
    ctx.prec = 256
    V = 16 * arb.pi() ** 3 / 105
    tail = Q(comb(2000, 3), 2) * (R2 - 1 - 4 / (12 - breaks[3] ** 2)) ** 5
    lin = V * arb(R2).sqrt() ** 7 - theta - tail - p[0] + g / unit
    quad = (4 * arb.pi() / 7).sqrt() ** 7 * Q(16803837047543, 200000000000000)
    assert lin > 0 and quad > 0

    def root(r):
        return 2 * V * r / (lin + (lin**2 + 4 * quad * r).sqrt())

    base = root(Q(1))
    final = root(1 - Q(1851, 2 * unit))
    print("D7 without exterior", base)
    print("D7 with exterior", final)
    return base, final


if __name__ == "__main__":
    g = compare()
    print("D7 minimum", float(g))
    guaranteed = Q(1400314, 1000)
    assert g > guaranteed
    base, final = endpoint(guaranteed)
    assert base < Q(316432886393304, 10**15)
    assert final < Q(316140880000797, 10**15)
    print("PASS D7")
