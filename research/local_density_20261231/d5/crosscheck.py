"""Alternate angular replay via a32. This file does not use a44's angular routines."""

import json, sys, os
from pathlib import Path
from math import comb
from multiprocessing import Pool
import numpy as np
from flint import fmpq as Q

sys.path.insert(0, str(Path(os.environ["A"]).resolve().parent / "a32"))
import reopt_angular as alt

if not __debug__:
    raise RuntimeError("Assertions are required")
t = alt.t
old = alt.price


def run(layers):
    name = {2: "two", 3: "three"}[layers]
    path = Path("certificates") / (name + ".json")
    X = alt.X
    coeff = [8254697, 11686583, 0, 0, 0, 0, 0, 4202553]
    a = Q(2383 if layers == 2 else 2405, 24000)
    f = sum(u * v for u, v in zip(coeff, alt.harmonics(3, 7))) / 10**7
    f0 = Q(coeff[0], 10**7)
    bonus = 6 * a * (13 * f0 - f(1))
    w = 8 * a * (f((3 * X - 1) / 2) - f(Q(-59, 100)))

    # Reconstruct the original nonedge reserve using the price polynomial
    # on (.12,.22). The other intervals only need this below .46.
    def price(limit):
        cuts = old(limit)
        W = -cuts[3][2]
        for lo, hi, p in cuts:
            end = lo
            for top in sorted({hi} | {x for x in [t(-60), t(460)] if lo < x < hi}):
                val = (
                    p + W
                    if t(120) <= end < t(460)
                    else p - 84 * a * f0
                    if end >= t(460)
                    else p
                )
                yield end, top, val
                end = top

    alt.price = price
    alt.scale = 2**29
    poly, pair, cost = alt.witness(path, 45, layers)
    epsilon = Q(1, 250) if layers == 2 else Q(71, 20000)
    gain = cost - comb(45, 3) * epsilon
    assert gain == Q(json.loads(Path("wedge-gains.json").read_text())[name])
    pieces = list(alt.partition(pair, 45, 505))
    assert pieces[0][0][0] == -1 and pieces[-1][0][1] == t(505)
    assert all(x[0][1] == y[0][0] for x, y in zip(pieces, pieces[1:]))
    roots = [alt.powers(poly), alt.powers(poly + alt.li_kernel())]
    stats = [0, 0, 0]

    def search(box, polys, limit, depth):
        T, H = polys
        if T is not None and int(T.max()) <= limit:
            stats[0] += 1
            return
        if alt.impossible(box):
            stats[2] += 1
            return
        if box[0][1] <= t(224) or sum(u for _, u in box) <= t(1160):
            if int(H.max()) <= limit:
                stats[1] += 1
                return
            T = None
        elif box[0][0] > t(224) and sum(l for l, _ in box) > t(1160):
            H = None
        assert depth < 110, box
        i = max(range(3), key=lambda j: (box[j][1] - box[j][0], j))
        a, b = box[i]
        m = (a + b) / 2
        sub = [(None, None) if h is None else alt.children(h, i) for h in (T, H)]
        for ints, hs in zip([(a, m), (m, b)], zip(*sub)):
            search(box[:i] + [ints] + box[i + 1 :], hs, limit, depth + 1)

    def extend(start, box, fees, polys):
        if len(box) < 3:
            for j in range(start, len(pieces)):
                I, charge = pieces[j]
                extend(
                    j, box + [I], fees + [charge], [alt.project(z, I) for z in polys]
                )
            return
        if alt.impossible(box):
            stats[2] += 1
            return
        add = fees[0][:, None, None] + fees[1][None, :, None] + fees[2][None, None, :]
        lo, hi = box[0]
        if t(-60) <= lo < t(460) <= box[1][0]:
            assert hi <= t(460)
            correction = [int((z * alt.scale).ceil()) for z in alt.bern(w, lo, hi)]
            assert max(map(abs, correction)) < 2**32
            add = add + np.array(correction, dtype=np.int64)[:, None, None]
        rhs = (
            epsilon + (bonus if lo >= t(460) else 0) + (t(177) if lo >= t(490) else 0)
        )
        search(
            box,
            [alt.ceiling(h) + add for h in polys],
            int((rhs * alt.scale).floor()),
            0,
        )

    extend(0, [], [], roots)
    print("Cross-check", name, "gain", gain, "boxes", stats, flush=True)


if __name__ == "__main__":
    with Pool(2) as pool:
        pool.map(run, [2, 3])
    print("PASS alternate angular checks")
