"""Finite dual for the degree-155 comparison class based on Urban's flat data."""

import argparse
import json
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq as Q

from check import HERE, N, diagonals, extract, flat, laguerre, quadratic, require

FLOOR = Q(2242833, 10**8)
DEGREE = 155


def control(doc, *, path=HERE / "nodes.json", degree=DEGREE, floor=FLOOR, label="Urban"):
    local = extract(doc)
    unit = doc["unit"]
    k = len(local["B"])
    pieces = diagonals(local, [0] * k)
    old = laguerre(local["z"])
    t, end = Q(local["T"]), 4 + 2 * Q(local["e"])
    nodes = json.loads(path.read_bytes())
    require(len(nodes) == degree + 1, "wrong number of dual nodes")
    columns, scales, offsets, vectors = [], [], [], []
    for kind, r in nodes:
        r = Q(r)
        require((kind == 0 and r >= 0) or (kind == 1 and 1 <= r <= t)
                or (kind == 2 and t <= r <= end) or (kind == 3 and r >= end),
                "dual node outside its domain")
        s = arb(16*r)
        basis = [arb(1), 1 - s/8]
        for j in range(1, degree):
            basis.append(((2*j + 8 - s)*basis[-1] - j*basis[-2])/(j + 8))
        if kind == 0:
            basis = [-(-1)**j * v for j, v in enumerate(basis)]
        scale = arb(Q(2)**(-int(11*r)))
        columns.append([scale*v for v in basis])
        scales.append(scale)

        d, v = arb(0), [arb(0)]*k
        if kind == 1:
            factor = (s / 2).exp() / N
            d = factor * next(p(r) for lo, hi, p in pieces if lo <= r <= hi)
            x = (r - 1) / (t - 1)
            u = 2*x - 1
            polys = [Q(1), u]
            while len(polys) < k:
                polys.append(2*u*polys[-1] - polys[-2])
            v = [factor*(1-x)*p for p in polys]
        if kind == 2:
            d = -arb(old(16*r))
        offsets.append(d)
        vectors.append(v)

    lam = floor * 40320 / 256
    target = arb_mat([[lam * (-1)**j - 1] for j in range(degree+1)])
    # Arb encloses the solution to the exact square system. The dyadic
    # scaling only changes coordinates. Undo it before forming the bound.
    sol = arb_mat(columns).transpose().solve(target)
    weights = [sol[i, 0] * scale for i, scale in enumerate(scales)]
    require(all(w > 0 for w in weights), "uncertified dual weights")
    offset = sum(w*d for w, d in zip(weights, offsets))
    y = [sum(w*a[j] for w, a in zip(weights, vectors)) for j in range(k)]
    residual = (offset - N * quadratic(y, local["B"]) / 2) / unit
    require(residual > Q(3, 10**7), "insufficient Schur complement slack")
    print("Positive weights", len(weights), "residual", residual.str(12))
    print("PASS", label, "comparison class through degree", degree, "has density quotient >", floor)
    return floor


def check_control(sp2):
    with ctx.workprec(768):
        return control(flat(sp2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path, required=True)
    check_control(parser.parse_args().sp2)
