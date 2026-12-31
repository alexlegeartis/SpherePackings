"""Unrestricted 7D volume gain from signed kernels on three nested sets."""

import os
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
sys.path.insert(0, os.environ["UPSTREAM_D7"])
from itertools import product

import radial
from localized_verify import (
    R2,
    As,
    Bs,
    G,
    L,
    Mat,
    Ms,
    Poly,
    Q,
    X,
    ad,
    add,
    arb,
    bil,
    breaks,
    cheby,
    check,
    check_data,
    col,
    comb,
    combine,
    ctx,
    dot,
    here,
    json,
    lru_cache,
    mq,
    np,
    p,
    positive_definite,
    prices,
    qcheck,
    spot,
    tensor,
    theta,
    ultras,
    z,
)

here7 = Path(__file__).resolve().parent
scale = 10**12
unit = 10**6
guaranteed = Q(1926382, 1000)


def readvec(w):
    assert all(type(k) == int for k in w)
    return [Q(v, scale) for v in w]


def lift(block, i, j):
    n = block.nrows()
    m = max(len(Bs[i]) - j, n)
    assert block.ncols() == n and n <= m and block == block.transpose()
    T = (
        Mat([[f[k] for k in range(n)] for f in cheby(n - 1)[:n]])
        * Mat([[f[k] for k in range(n)] for f in L[:n]]).inv()
    )
    C = T.transpose() * block * T
    return Mat(
        [[C[u, v] if max(u, v) < n else Q(0) for v in range(m)] for u in range(m)]
    )


def angular(obj):
    matrices = [Mat([readvec(row) for row in block]) for block in obj["C"]]
    d = len(matrices)
    assert 7 <= d <= 13 and [b.nrows() for b in matrices] == list(range(d, 0, -1))
    i = obj["b"]
    for j, m in enumerate(matrices):
        T = lift(m, i, j)
        if j:
            if j < len(Bs[i]):
                B = Bs[i][j]
                for r in range(B.nrows()):
                    for t in range(B.ncols()):
                        T[r, t] += B[r, t] * unit
            positive_definite(T)
        else:
            positive_definite(m)
            degree_zero = T
    Y = cheby(d - 1)
    H = tensor([matrices], Y, Y, 12)
    W = (H + H.transpose(2, 0, 1) + H.transpose(1, 2, 0)) * Q(1, 3)
    f = sum(W[i, j, k] * X ** (j + k) for i, j, k in product(range(13), repeat=3))
    assert f.degree() <= 2 * d - 2
    gs = ultras(7, 2 * d - 2)
    h = []
    p = f
    for j in range(2 * d - 2, -1, -1):
        a = p[j] / gs[j][j]
        h.insert(0, a)
        p -= a * gs[j]
    assert not p
    price = readvec(obj["a"])
    assert len(price) == 12
    assert all(x <= 0 for x in h[13:])
    price = price + [Q(0)] * len(h[13:])
    (mu,) = readvec([obj["mu"]])

    def shifts(n):
        return [(n - 2) * x - y for x, y in zip(price, h[1:])]

    def gain(n):
        return mu * comb(n, 3) - n * (f(1) / 6 + sum(shifts(n)) / 2) - comb(n, 2) * h[0]

    U = combine(W, sum(a * g for a, g in zip(price, G[1:])))
    U[0, 0, 0] += mu
    return U, shifts, gain, degree_zero


def base_gain(i, correction=None, localized=None):
    # The first Legendre sum is the count. The last coordinate is 1.
    # Eliminate every remaining coordinate, including the four spot sums.
    k = len(Bs[i])
    n = k if correction is None else correction.nrows()
    assert n >= k
    d = n + (4 if i == 0 else 0)
    B = Mat(d + 1, d + 1)
    for j in range(k):
        for l in range(k):
            B[j, l] = unit * Bs[i][0][j, l]
        B[j, d] = B[d, j] = unit * ad[i][j]
    B[d, d] = unit * ad[i][k]
    if correction is not None:
        for j in range(n):
            for l in range(n):
                B[j, l] += correction[j, l]
    if i == 0:
        T = Mat(8, d + 1)
        for j, a in enumerate([0, 1, 2, n, n + 1, n + 2, n + 3, d]):
            T[j, a] = 1
            if j < 3:
                T[j, d] = -1
        H = unit * Ms[0]
        if localized is not None:
            for j in range(7):
                for l in range(7):
                    H[j, l] += localized[j, l]
        B += T.transpose() * H * T
    D = Mat([[B[i, j] for j in range(1, d)] for i in range(1, d)])
    positive_definite(D)
    P = Mat([[B[i, j] for j in range(1, d)] for i in [0, d]])
    C = Mat([[B[i, j] for j in [0, d]] for i in [0, d]]) - P * D.inv() * P.transpose()
    return lambda n: n * dot([n, 1], C) / 6


def verify(data):
    limits = data["limits"]
    assert len(limits) == 3
    for (lo, hi), m in zip(limits, [144, 220, 414]):
        assert type(lo) == type(hi) == int and 0 <= lo <= hi <= m and hi > 2
    parts = {}
    for obj in data["parts"]:
        b = obj["b"]
        assert b in range(3) and b not in parts
        parts[b] = angular(obj)
    assert set(parts) == {0, 1, 2}
    v = [col([int(j in (0, 4, 8)[: i + 1]) for j in range(14)]) for i in range(3)]
    for j in range(12):
        M = As[j + 1] * unit
        for b, (_, shifts, _, _) in parts.items():
            w = min(shifts(n)[j] for n in limits[b])
            M += v[b] * v[b].transpose() * w
        positive_definite(M)
    # Test the extra residual after Hesse’s original first-shell prices.
    q = qcheck.qs()
    assert 8 * (1 - Q(1, 20)) > breaks[4] ** 2
    for i, polynomial in enumerate(q):
        qcheck.check(i, polynomial)
    local = data["local"]
    assert local in (0, 1)
    if local:
        assert limits[0][0] >= 3
        blocks = [
            mq(m) / scale for m in json.loads((here / "localized.json").read_text())
        ]
        assert len(blocks) == 4
        for i, m in enumerate(blocks):
            assert m.nrows() == m.ncols() == 7
            positive_definite(m if i == 0 else m + unit * Ms[i])

        @lru_cache(None)
        def anchor(i, j):
            return tensor([blocks], spot(i), spot(j), 12)

        @lru_cache(None)
        def repeated(i):
            V = spot(i)
            f = sum((1 - X**2) ** j * bil(V, m, V) for j, m in enumerate(blocks)) / 3
            assert f.degree() <= 12
            return f

    eps = Q(1, 1000)

    # Urban’s check compares against -eps. Subtract the same number here.
    def mod(den):
        def modify(s, t, A):
            H = add(np.full((13,) * 3, Q(0), object), A)
            H[0, 0, 0] -= eps
            for b, (U, _, _, _) in parts.items():
                if b >= s:
                    H += U
            k = unit * sum(
                (m - hi) * price / (hi - 2)
                for m, (_, hi), price in zip(
                    [144, 220, 414][s:], limits[s:], prices[s:]
                )
            )
            if s == 0 and local:
                x, y, z = t
                H += (
                    anchor(x, y)
                    + anchor(y, z).transpose(2, 0, 1)
                    + anchor(z, x).transpose(1, 2, 0)
                ) * Q(1, 3)
            for j, u in enumerate(t):
                p = Poly()
                if u == 7:
                    p -= k * (X - Q(1, 2))
                if s == 0:
                    if u < 6:
                        p -= q[u] / (limits[0][1] - 2)
                    if local:
                        p += repeated(u) / den
                for d, c in enumerate(p.coeffs()):
                    H[tuple(d * int(i == j) for i in range(3))] += c
            return H

        return modify

    for s in range(3):
        for n in limits[0] if s == 0 and local else [3]:
            print("checking shell", s, "denominator", n - 2, flush=True)
            check(s, eps, degree=12, modifier=mod(n - 2), extended=True)
    F = []
    for i, (_, hi) in enumerate(limits):
        g = base_gain(
            i,
            parts[i][3] if i in parts else None,
            blocks[0] if local and i == 0 else None,
        )
        F.append([g(n) + (parts[i][2](n) if i in parts else 0) for n in range(hi + 1)])
    return F


MAX = (144, 220, 414)


def uniform():
    # The layer of a triple is the largest of the three shell labels.
    for s, k in enumerate([108, 133, 133]):
        check(s, Q(k, 10**5), modifier=lambda s, t, A: A, extended=(s < 2))
    F = []
    for i, k in enumerate([-25, 0, 133]):
        g = base_gain(i)
        F.append([g(n) + Q(k, 10**5) * comb(n, 3) for n in range(MAX[i] + 1)])
    return F


def ordered_minimum(F, limits, slopes):
    # At step i, prefix[t] minimizes the cost up to i with n_i <= t.
    prefix = [(Q(0), ())] * (MAX[-1] + 1)
    for (lo, hi), row, slope in zip(limits, F, slopes):
        new = []
        best = None
        for n, prior in enumerate(prefix):
            if lo <= n <= hi and prior is not None:
                val, path = prior
                cand = (val + row[n] - slope * n, path + (n,))
                if best is None or cand < best:
                    best = cand
            new.append(best)
        prefix = new
    assert prefix[-1] is not None
    return prefix[-1]


def enumerate_counts(C, F, limits, slopes, minimum, ids):
    """Second check with integer arithmetic and no prefix minima."""
    # Round all four summands down separately at scale 10^6.
    rows = []
    for row, (lo, hi), s in zip(F, limits, slopes):
        rows.append(
            [(n, int((unit * (row[n] - s * n)).floor())) for n in range(lo, hi + 1)]
        )
    constant = int((unit * C).floor())
    count = 0
    best = None
    for i, x in rows[0]:
        for j, y in rows[1]:
            if j < i:
                continue
            base = constant + x + y
            for k, t in rows[2]:
                if k < j:
                    continue
                g = base + t
                if best is None or g < best:
                    best = g
                count += 1
    assert count > 0 and best <= unit * minimum < best + 4
    assert best > unit * guaranteed
    assert len(ids) == 3 and ids[0] <= ids[1] <= ids[2]
    assert all(lo <= n <= hi for n, (lo, hi) in zip(ids, limits))
    assert C + sum(f[n] - s * n for f, s, n in zip(F, slopes, ids)) == minimum
    print("Explicitly enumerated", count, "ordered count triples")
    return count


def tangent(F, limits, w):
    s = [Q(x) for x in w["slopes"]]
    c = [Q(x) for x in w["column"]]
    assert len(s) == 3 and len(c) == 14
    for j in range(4):
        radial.charge(j, c, sum(s[j:], Q(0)))
    C = unit * (theta - dot([u - v for u, v in zip(z, c)], As[0].inv()) / 2)
    val, ids = ordered_minimum(F, limits, s)
    return C + val, ids, enumerate_counts(C, F, limits, s, C + val, ids)


def cover(boxes):
    # For each ordered pair n0,n1, merge the certified n2 intervals.
    total = 0
    for n0 in range(MAX[0] + 1):
        for n1 in range(n0, MAX[1] + 1):
            end = n1 - 1
            for lo, hi in sorted(
                t for a, b, t in boxes if a[0] <= n0 <= a[1] and b[0] <= n1 <= b[1]
            ):
                if hi < n1:
                    continue
                assert max(lo, n1) == end + 1, (n0, n1, end + 1)
                end = max(end, hi)
            assert end == MAX[2], (n0, n1, end + 1)
            total += end + 1 - n1
    assert total == 5938765
    print("All ordered triples of counts covered:", total)


def group(file):
    import io
    from contextlib import redirect_stdout

    buf = io.StringIO()
    out = []
    with redirect_stdout(buf):
        data = json.loads(file.read_text())
        if file.stem == "uniform":
            F = uniform()
            limits = [[0, m] for m in MAX]
        else:
            F = verify(data)
            limits = data["limits"]
        for w in data["tangents"]:
            box = w["box"]
            assert len(box) == 3 and all(
                type(a) == type(b) == int and lo <= a <= b <= hi
                for (a, b), (lo, hi) in zip(box, limits)
            )
            g, ids, count = tangent(F, box, w)
            # Round down for the human-readable record. Proof comparisons use g.
            scaled = int((g * 10**9).floor())
            print(
                w["label"],
                box,
                "minimizer",
                ids,
                "gain >=",
                f"{scaled // 10**9}.{scaled % 10**9:09d}",
            )
            out.append((w["label"], box, str(g), count))
    return file.name, buf.getvalue(), out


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


def run(workers=1):
    from concurrent.futures import ProcessPoolExecutor

    check_data()
    files = sorted((here7 / "certificates").glob("*.json"))
    cases = {}
    total = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, log, records in pool.map(group, files):
            print(name)
            print(log, end="", flush=True)
            for label, box, g, count in records:
                total += count
                assert label not in cases
                cases[label] = (box, Q(g))
    assert total == 5938765
    cover([b for b, v in cases.values()])
    value, label = min((v, l) for l, (b, v) in cases.items())
    print("Smallest certified gain in case", label)
    g = guaranteed
    assert value > g
    base, final = endpoint(g)
    assert base < Q(316421770541384, 10**15)
    assert final < Q(316129774346961, 10**15)
    print("PASS 7D. Unrestricted density < 0.316129774346961.")


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
