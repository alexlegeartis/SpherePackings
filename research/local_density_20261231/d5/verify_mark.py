"""Combined radial, price and opposite-side check. Uses a44's Arb overlap formulas."""

from recompose import *
import paircheck as pc
from transfers import blocks, tips
from time import monotonic
from flint import arb_mat as AM

X = c.X
marked = json.loads(Path("certificates/tangents.json").read_text())


def region(typ):
    if typ == -1:
        return 2000, 2010, 0
    if typ == -2:
        return 2280, 2500, 2
    if typ == -3:
        return 2500, 2600, 3
    assert 0 <= typ < 8
    return priced.marks[typ][:3]


def cash(i, typ, low, high):
    if i >= 0 and typ == -1:
        if i == 4:
            z = next(r for a, b, r in blocks if a <= low < high <= b)
            return [
                (2000, 2010, z),
                (2010, 2020, tips),
                (2020, 2060, 0),
                (2060, 2280, -60),
                (2280, 6000, 0),
            ]
        if i >= 5:
            return [
                (2000, 2010, priced.marks[i][4]),
                (2010, 2060, 0),
                (2060, 2280, -60),
                (2280, 6000, 0),
            ]
        if i == 0:
            return [
                (2000, 2010, 70),
                (2010, 2140, -60),
                (2140, 2180, -120 - tips),
                (2180, 2280, -120),
                (2280, 6000, 0),
            ]
        return [
            (2000, 2010, priced.marks[i][4]),
            (2010, 2280, -120 if i < 3 else -60),
            (2280, 6000, 0),
        ]
    if i >= 0 and typ >= 0:
        return [(2000, 2010, 120), (2010, 6000, 0)]
    return [(2000, 6000, 0)]


@lru_cache(None)
def splitmat(axis, side, degree):
    if axis == 2:
        return AM(c.halves(degree)[side].transpose())
    v = c.halves(3 if axis == 0 else 6)[side]
    if axis == 0:
        return AM(
            [
                [v[i // 7, j // 7] if i % 7 == j % 7 else 0 for j in range(28)]
                for i in range(28)
            ]
        )
    return AM(
        [
            [v[i % 7, j % 7] if i // 7 == j // 7 else 0 for j in range(28)]
            for i in range(28)
        ]
    )


def separated(values, table, ramp, box, deg, bound, sign):
    (d, D), (e, E), (u, U) = box
    v = c.bern(X, d, D, 3)
    w = c.bern(X, e, E, 6)
    r = c.bern(X**2, d, D, 3)
    s = c.bern(X**2, e, E, 6)
    z = c.bern(X, u, U, deg)
    offs = [arb((a + b - bound**2) * sign) for a in r for b in s]
    gain = [arb(-2 * a * b * sign) for a in v for b in w]
    test = []
    scale = arb(0)
    for i, b in enumerate(table):
        start = i * (deg + 1)
        for j, k in enumerate(ramp):
            h = values[start + j] - b - k
            t0 = offs[i] + gain[i] * z[j]
            test.append((h, t0))
            if not h <= 0:
                if not t0 < 0:
                    return False
                scale = max(scale, (-h / t0).upper())
    scale += arb(Q(1, 2**128))
    return all(h + scale * q <= 0 for h, q in test)


def check3(m0, box, deg, lo, hi):
    def visit(m, b, depth=0):
        (d, D), (e, E), (u, U) = b
        if c.alpha(D, E, lo) < u or c.alpha(d, e, hi) > U:
            return 1
        vals = m.entries()
        if all(x <= 0 for x in vals):
            return 1
        if u >= 0:
            floor = pc.vol(D, E, u)
            if all(x <= floor for x in vals):
                return 1
            base = pc.vol(*[(x + y) / 2 for x, y in b])
            p = pc.linear(d, D, pc.radial(d, D, e, U), pc.radial(D, d, E, u), 3)
            q = pc.linear(e, E, pc.radial(e, E, d, U), pc.radial(E, e, D, u), 6)
            r = pc.linear(u, U, pc.angular(D, E, u), pc.angular(d, e, U), deg)
            table = [base + v + w for v in p for w in q]
            if all(
                x <= table[i // (deg + 1)] + r[i % (deg + 1)]
                for i, x in enumerate(vals)
            ):
                return 1
            if U > c.alpha(d, e, lo) and separated(vals, table, r, b, deg, lo, 1):
                return 1
            if u < c.alpha(D, E, hi) and separated(vals, table, r, b, deg, hi, -1):
                return 1
        if depth >= 58:
            raise ValueError([float((l + h) / 2) for l, h in b], float(lo), float(hi))
        axis = max(range(3), key=lambda l: b[l][1] - b[l][0])
        x, z = b[axis]
        y = (x + z) / 2
        total = 0
        for side, part in enumerate([(x, y), (y, z)]):
            a = splitmat(axis, side, deg)
            total += visit(
                m * a if axis == 2 else a * m,
                b[:axis] + (part,) + b[axis + 1 :],
                depth + 1,
            )
        return total

    return visit(m0, box)


def pair(box, j, k, ps, mul, offset, lo, hi):
    (d, D), (e, E), (u, U) = box
    deg = max(16, 2 * [14, 6, 6, 0][max(j, k)])
    a = c.tensor(c.phi[j], d, D, 3)
    v = c.tensor(c.phi[k], e, E, 6)
    h = c.tensor(ps, e, E, 6) / mul
    vals = []
    for l, m in enumerate(c.A):
        data = a * m * v.transpose()
        vals.append(
            [
                data[i, j0] - (h[j0, l] if l < len(ps) else 0)
                for i in range(4)
                for j0 in range(7)
            ]
        )
    vals.append([Q(1)] * 28)
    ang = c.tensor(c.G + [sum(pc.H[max(j, k) :], -offset / unit)], u, U, deg)
    return check3(AM(c.M(vals).transpose() * ang.transpose()), box, deg, lo, hi)


def verify(key):
    tic = monotonic()
    row = marked[key]
    rows[key] = row
    i, n, p, js, low, high, light, ff = [
        row[j] for j in ["i", "n", "p", "j", "l", "h", "light", "ff"]
    ]
    assert type(i) == int and (i == -2 or 0 <= i < 8)
    ex = row.get("ex", 0)
    assert ex in [0, 60] and bool(row["half"]) == (not ex)
    assert 1 <= p <= 4 and ff in [0, 1] and (not light or i in [0, 1])
    v, s, r, tv = unpack(key)
    assert p != 4 or tv >= 0
    assert n not in [0, 46] or r >= 0
    assert n != 42 or r <= 0
    coeff = [[counts.dot(co, c.phi[j]) for co in v] for j in range(4)]
    for j in range(4):
        coeff[j][0] -= counts.D[j]
    l, h, j = region(i)
    assert l <= low < high <= h
    mark = (t(low), t(high))
    c.nonnegative(sum(coeff[j]) - s, *mark)
    report = {}
    for typ in [-1] + js + [-2, -3]:
        a, b, k = region(typ)
        a = t(a)
        b = t(b)
        ps = coeff[k].copy()
        if typ == -1:
            ps[0] -= r + (X - 2) / 50
        if typ >= 0:
            ps[0] -= tv
        mul = Q(p, 2) if typ >= 0 else Q(p)
        top = c.alpha(mark[1], b)
        if typ <= -2 and not ff:
            report[typ] = counts.positive_rows(ps, c.G[: len(ps)], a, b, Q(-1), top)
            continue

        def easy(l, h, demand):
            return (
                min((c.tensor(ps, a, b, 6) * cosines(len(ps) - 1, l, h)).entries())
                >= -mul * demand / unit
            )

        if typ == -1 and light:
            cuts = [
                (l, min(top, h if h < t(505) else t(510)), q)
                for l, h, q in priced.charges
                if l < top
            ]
            assert cuts[-1][1] == top
        elif typ >= 0 and ex:
            assert top > t(300)
            cuts = [
                (Q(-1), Q(0), c.P()),
                (Q(0), t(300), c.P()),
                (t(300), top, c.P([-2 * ex])),
            ]
        else:
            cuts = [(Q(-1), Q(0), c.P()), (Q(0), top, c.P())]
        count = 0
        for x, y, q in cuts:
            for low2, high2, extra in cash(i, typ, low, high):
                lo = t(low2)
                hi = t(high2)
                u = max(x, c.alpha(mark[0], a, hi))
                U = min(y, c.alpha(mark[1], b, lo))
                if u >= U:
                    continue
                if easy(u, U, 0):
                    count += 1
                    continue
                try:
                    count += pair(
                        (mark, (a, b), (u, U)), j, k, ps, mul, c.P([extra]) - q, lo, hi
                    )
                except Exception as exc:
                    raise RuntimeError(key, i, typ, extra, exc)
        report[typ] = count
    W, r0, v0 = norm(key)[3:]
    gain = W + n * r0 + (p - 1) * v0
    print(
        "COVER",
        key,
        "score",
        float(gain),
        "leaves",
        report,
        "time",
        round(monotonic() - tic, 2),
        flush=True,
    )
    return str(gain)
