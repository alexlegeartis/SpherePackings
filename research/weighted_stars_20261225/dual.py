"""Limits of a fixed scalar count method, with the same inputs and degree."""

import json
from bisect import bisect_right
from pathlib import Path

from compact_profiles_20261212.verify import rational
from flint import arb, arb_mat, ctx
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
FLOOR = {37: "0.00002058388288234", 44: "0.0000018081277320523"}
DECREASE = {37: "0.087699", 44: "0.518127"}


def angular_value(x, r):
    """Use the same two-shell g as in the packing bound, at one exact node."""
    R, F = [list(map(Q, r[key])) for key in ("knots", "phi")]
    assert x >= 0
    if x > R[-1]:
        return arb(0)
    i = min(len(R) - 1, bisect_right(R, x))
    h = (-arb(F[i - 1] + (F[i] - F[i - 1]) * (x - R[i - 1]) / (R[i] - R[i - 1]))).exp()
    a, b = (Q(r["w"][0]), Q(r["k"]) ** 2) if x > R[r["split"]] else (1, 1)
    return h * (2 * a - b * h) / sum(map(Q, r["gegenbauer"]))


def check(n, r, proof, codes, row):
    """Enclose the unique solution to p + sum y_i r_i = lambda e."""
    ctx.prec = 768
    nodes = list(map(Q, json.loads((HERE / f"nodes{n}.json").read_text())))
    s = Q(proof["s0"])
    assert s == Q(r["s0"]) and r["dimension"] == n
    d = len(proof["laguerre"]) - 1
    assert d == 135 and len(codes) == {37: 10, 44: 6}[n]
    a = Q(n, 2)
    rows = []
    for t in nodes:
        u = arb(abs(t))
        L = [arb(1), 1 - u / a]
        for k in range(1, d):
            L.append(((2 * k + a - u) * L[-1] - k * L[-2]) / (k + a))
        if t < 0:
            rows.append(
                [-((-1) ** k) * p for k, p in enumerate(L)] + [0] * (len(codes) + 1)
            )
        else:
            v = t / s
            assert v >= 1
            e = (u / 2).exp()
            rows.append(
                L
                + [-e * angular_value(v - 1, r)]
                + [-e / M if v < tau else 0 for tau, M in codes]
            )
    if n == 44:
        # The LP uses D_6 >= 0, in addition to the 141 point evaluations.
        rows.append([0] * (d + len(codes) + 1) + [-1])
    rows.append([-((-1) ** k) for k in range(d + 1)] + [0] * (len(codes) + 1))
    assert len(rows) == d + 2 + len(codes)
    mat = arb_mat(rows).transpose()
    y = mat.solve(arb_mat([[-1] for _ in rows]))
    assert all(y[i, 0] > 0 for i in range(len(rows)))
    value = y[len(rows) - 1, 0] * (arb(s) / 8) ** arb(a) / arb(a + 1).gamma()
    lower = rational(FLOOR[n])
    assert arb(lower) < value
    prev, new = map(rational, (row["previous"], row["upper"]))
    assert 100 * (1 - new / lower) > rational(DECREASE[n])
    if n == 37:
        assert 100 * (1 - lower / prev) < rational("0.000033")
    return f"  fixed scalar program > {FLOOR[n]}"
