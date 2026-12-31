from wedge import *
from extra_layer import read_blocks
import numpy as np
from four_volume import check as verify_volume


def prove(borrow):
    assert borrow in (2, 3)
    key, need = ("two", 6790) if borrow == 2 else ("three", 7740)
    if borrow == 3:
        verify_volume()
    prefactor = g.a if borrow == 2 else t(2405) / 24
    s0, poly, loss, bonus, wed = wedge(prefactor)
    assert min(coefficients) >= 0
    x = g.ideal[2](s0)
    c.nonnegative(-poly, Q(-1), x)
    c.nonnegative(1 - poly, x, t(250))
    c.nonnegative(poly.derivative(), x, g.wmax)
    c.nonnegative(3 - poly.derivative(), x, g.wmax)
    assert t(395) * (1 + abs(x)) < t(648)
    assert 2 * (1 + max(abs(x), g.wmax)) * t(395) ** 2 < t(648)
    assert t(250) > g.wmax * t(395) / t(648)
    assert (
        2160 * g.a + 28 * g.v * 36 < 3000
        and 8 * g.d2 * Q(17, 4) + 28 * g.v * 204 < 20000
    )
    assert bonus > 0 and loss > 0
    # Common neighbors of three near vertices. Project onto dimension two.
    # lambda_min >= .22, even with one inner product down to -.10.
    assert (1 - t(220)) * (1 - t(220) - t(100)) > 2 * t(505) ** 2
    m = (3 * t(460)) ** 2 / (3 + 6 * t(505))
    z = t(505) + 3 * (t(505) - t(460)) ** 2 / (2 * t(220))
    assert 1 > z > m > 0 and (z - m) / (1 - m) < t(309)
    assert (4 * t(309) + 1) ** 2 < 5
    tic = monotonic()
    path = Path("certificates") / (key + ".json")
    n = 45
    bound = 505
    tol = Q(1, 250) if borrow == 2 else Q(71, 20000)
    w, f, constant, r = read_blocks(path, n, borrow)
    gain = comb(n, 2) * r - n * constant - comb(n, 3) * tol
    assert gain > need
    b.charges = []
    for l, h, y in qprime(loss):
        if l < s0 < h:
            b.charges.extend([(l, s0, y), (s0, h, y)])
        else:
            b.charges.append((l, h, y))
    assert any(r[0] == s0 for r in b.charges)
    assert any(r[0] == g.edge for r in b.charges)
    assert b.charges[0][0] == -1 and b.charges[-1][1] == t(505)
    intervals = b.prices(f, n, bound == 510)
    assert intervals[0][0][0] == -1 and intervals[-1][0][1] == t(bound)
    assert all(x[0][1] == y[0][0] for x, y in zip(intervals, intervals[1:]))
    F = w.numer_denom()
    V = (w + b.li_poly()).numer_denom()
    fee = [q for _, q, _ in intervals]

    def modest(x):
        return max(-int(x.min()), int(x.max())) < 2**59

    assert all(map(modest, fee))
    total = 0
    for i, (u, p, first) in enumerate(intervals):
        Fi = b.project(F, first)
        Vi = b.project(V, first)
        for j in range(i, len(intervals)):
            v, q, second = intervals[j]
            Fj = b.project(Fi, second)
            Vj = b.project(Vi, second)
            for k in range(j, len(intervals)):
                z, y, third = intervals[k]
                box = (u, v, z)
                if b.excluded(box):
                    continue
                sup = b.dyadic(b.project(Fj, third))
                cap = b.dyadic(b.project(Vj, third))
                assert modest(sup) and modest(cap)
                addon = p[:, None, None] + q[None, :, None] + y[None, None, :]
                # This root box lies in the two-edge region. The first
                # coordinate is the missing edge, also on the sorted diagonal.
                if v[0] >= g.edge and u[1] <= g.edge and u[0] >= s0:
                    charge = np.array(
                        [int((t * b.S).ceil()) for t in c.bern(wed, *u, 14)],
                        dtype=np.int64,
                    )
                    assert max(abs(charge)) < 2**35
                    addon = addon + charge[:, None, None]
                queue = [(box, sup + addon, cap + addon, 0)]
                while queue:
                    B, T, R, d = queue.pop()
                    total += 1
                    allow = (
                        tol
                        + (bonus if B[0][0] >= t(460) else 0)
                        + (t(177) if B[0][0] >= t(490) else 0)
                    )
                    if int(T.max()) <= allow * b.S:
                        continue
                    if (B[0][1] <= t(224) or sum(e for a, e in B) <= t(1160)) and int(
                        R.max()
                    ) <= allow * b.S:
                        continue
                    if b.excluded(B):
                        continue
                    assert d < 126, (key, B, float(allow), float(T.max() / b.S))
                    idx = max(range(3), key=lambda l: B[l][1] - B[l][0])
                    a, h = B[idx]
                    for bounds, ta, ra in zip(
                        [(a, (a + h) / 2), ((a + h) / 2, h)],
                        b.split(T, idx),
                        b.split(R, idx),
                    ):
                        queue.append(
                            (B[:idx] + (bounds,) + B[idx + 1 :], ta, ra, d + 1)
                        )
    print(
        "COVERED",
        key,
        total,
        "floor",
        need,
        "unrounded",
        float(gain),
        "time",
        round(monotonic() - tic, 2),
        flush=True,
    )
    return key, str(gain)


if __name__ == "__main__":
    with Pool(2) as pool:
        out = dict(pool.map(prove, [2, 3]))
    Path("wedge-gains.json").write_text(json.dumps(out))
    print("PASS two wedge tests")
