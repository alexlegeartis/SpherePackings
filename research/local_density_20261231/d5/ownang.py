from pathlib import Path
import sys, os, json, itertools
from math import comb
from time import monotonic
from multiprocessing import Pool

sys.path[:0] = [os.environ["U"], os.environ["A"]]
import core as c, angular as b, graph as g, priced
from flint import fmpq as Q

t = g.t
root = Path("nw/certificates")


def read(name):
    return json.loads((root / (name + ".json")).read_text())


def data(joint):
    for l, h, v in priced.charges:
        if not joint or h <= g.s:
            yield l, h, v
        else:
            if l < g.edge:
                yield l, min(h, g.edge), v + g.W - g.d2 * (g.ys[2] - g.ys[2](g.s))
            if h > g.edge:
                yield max(l, g.edge), h, v - 84 * g.a * g.c2


def prove(key):
    tic = monotonic()
    n, borrow, bound, joint, tol, need = read("tests")[key]
    tol = Q(tol)
    bonus = 6 * g.a * g.b2 if joint else Q(0)
    w, f, constant, r = b.read(root / (key + ".json"), n, borrow)
    gain = comb(n, 2) * r - n * constant - comb(n, 3) * tol
    assert gain > need
    b.charges = list(data(joint))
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
                    assert d < 100, (key, B, float(allow), float(T.max() / b.S))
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
    c.matrices()
    b.regular()
    g.graph()
    assert (
        2160 * g.a + 28 * g.v * 36 < 3000
        and 8 * g.d2 * Q(17, 4) + 28 * g.v * 204 < 20000
    )
    # One sharper tolerance suffices at the high-count tail. Keep both
    # gains so the prior certificate can be reproduced unchanged.
    proof_tests = read("tests")
    with Pool(12) as pool:
        out = dict(pool.map(prove, read("tests")))
    Path("angular-gains.json").write_text(json.dumps(out))
    print("PASS", len(out))
    proof_tests["free46"][4:] = ["1/14", 3900]

    def read(name):
        assert name == "tests"
        return proof_tests

    key, result = prove("free46")
    Path("fortysix.json").write_text(json.dumps({key: result}))
