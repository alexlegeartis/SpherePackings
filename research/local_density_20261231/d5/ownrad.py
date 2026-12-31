from ownang import *
import counts
from functools import lru_cache
from collections import Counter

ledger = read("radial")
rows = ledger["rows"]
bands = read("fee")
unit = 10**6


@lru_cache(None)
def cosines(k, l, r):
    return c.tensor(c.G[: k + 1], l, r, k).transpose()


def prove_pos(x, y, deg=0):
    if min(x.entries()) >= 0:
        return 1
    assert deg < 50 and all(
        x[i, j] >= 0 for i in [0, x.nrows() - 1] for j in [0, x.ncols() - 1]
    ), (y, x[0, 0], x[-1, -1])
    return sum(
        prove_pos((h * x).transpose(), y, deg + 1) for h in c.halves(x.nrows() - 1)
    )


def unpack(key):
    r = rows[key]
    k = r["b"]
    assert len(r["v"]) == (k + 1) * 13 + 3 and 0 <= k <= 16
    assert all(type(x) == int for x in r["v"])
    *v, base, near, middle = (Q(i, 10**15) for i in r["v"])
    return counts.ranges(k + 1, v), base, near, middle


def tariff(i, kind):
    if kind == "new":
        p = priced.marks[i][3]
        return [
            (t(u), t(v), max(p if u >= 100 else 0, w))
            for u, v, w in zip(bands["cuts"], bands["cuts"][1:], bands["pay"][i])
        ]
    assert kind in ("old", "light") and (kind != "light" or i < 2)
    return priced.bands(i, kind == "light")


def check(key):
    d = rows[key]
    p = d["p"]
    v, s, r, tv = unpack(key)
    k = len(v) - 1
    u = [[counts.dot(co, c.phi[j]) for co in v] for j in range(4)]
    for j in range(4):
        u[j][0] -= counts.D[j]
    if p == 0:
        assert k == 0 and s == tv == 0 and d["i"] == -1
        for j in [0, 5, 6]:
            lo, hi, bidx = counts.intervals(j)
            value = u[bidx][0]
            if j == 0:
                value -= r + (c.X - 2) / 50
            c.nonnegative(value, lo, hi)
        return 3
    i = d["i"]
    lo, hi, bidx, _, _ = priced.marks[i]
    c.nonnegative(sum(u[bidx]) - s, t(lo), t(hi))
    height = t(hi)
    parts = [(Q(2), c.near, 0, r + (c.X - 2) / 50, tariff(i, d["t"]))]
    for j in set(d["j"]):
        a, h, bidx, _, _ = priced.marks[j]
        parts.append(
            (
                t(a),
                t(h),
                bidx,
                tv,
                [(Q(-1), t(300), 0), (t(300), t(620), 60 if d["half"] else 120)],
            )
        )
    for j in [5, 6]:
        a, h, bidx = counts.intervals(j)
        parts.append((a, h, bidx, 0, [(Q(-1), Q(1), 0)]))
    leaves = 1
    for a, h, bidx, adjust, fees in parts:
        assert c.ends[bidx] <= a < h <= c.ends[bidx + 1]
        assert fees[0][0] == -1 and fees[-1][1] >= c.alpha(height, h)
        assert all(z[1] == y[0] for z, y in zip(fees, fees[1:]))
        m = d["s"]
        cut = {a + (h - a) * Q(q, 2 * m + 1) for q in range(2 * m + 2)}
        if c.near <= a < h <= c.middle:
            amin = max(c.ends[bidx], c.near)
            amax = min(c.ends[bidx + 1], c.middle)
            cut.update(
                x for q in range(m + 1) if a < (x := amin + (amax - amin) * q / m) < h
            )
        segments = sorted(cut)
        for start, end in zip(segments, segments[1:]):
            rad = c.tensor([u[bidx][0] - adjust] + u[bidx][1:], start, end, 6)
            maxcos = c.alpha(height, end)
            for x, y, amount in fees:
                if x >= maxcos:
                    break
                assert y > x
                mat = rad * cosines(k, x, min(maxcos, y))
                if amount:
                    payment = Q(amount * p, unit)
                    mat += c.M(7, k + 1, [payment] * (7 * (k + 1)))
                leaves += prove_pos(mat, (key, start, end, x, y))
    return leaves


if __name__ == "__main__":
    counts.check_d()
    with Pool(18) as pool:
        cert = dict(zip(rows, pool.map(check, rows, chunksize=1)))
    print("PASSED", len(cert), "tangents", sum(cert.values()), "leaves")
    Path("rad-verified.json").write_text(json.dumps(cert))
