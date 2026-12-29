"""Finite dual obstruction for the fixed 37D angular kernel and radial degree."""

import json
from pathlib import Path
from flint import fmpq as Q, arb, arb_mat, ctx
from bisect import bisect_right
from verify import HERE, base, parameters


def angular_value(x, r):
    R, F = [list(map(Q, r[key])) for key in ("knots", "phi")]
    assert x >= 0
    if x > R[-1]:
        return arb(0)
    i = min(len(R) - 1, bisect_right(R, x))
    h = (-arb(F[i - 1] + (F[i] - F[i - 1]) * (x - R[i - 1]) / (R[i] - R[i - 1]))).exp()
    a, b = (Q(r["w"][0]), Q(r["k"]) ** 2) if x > R[r["split"]] else (1, 1)
    return h * (2 * a - b * h) / sum(map(Q, r["gegenbauer"]))


def evaluate(nodes):
    ctx.prec = 768
    data = json.loads((HERE / "result.json").read_text())
    r = json.loads(
        (HERE.parent / "two_shells_20261225/certificates/d37.json").read_text()
    )
    s = Q(json.loads((HERE / "radial.json").read_text())["s0"])
    codes = [parameters(row)[1:] for row in data["codes"]]
    a = Q(37, 2)
    rows = []
    for t in nodes:
        u = arb(abs(t))
        L = [arb(1), 1 - u / a]
        for k in range(1, 121):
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
    rows.append([-((-1) ** k) for k in range(122)] + [0] * (len(codes) + 1))
    mat = arb_mat(rows).transpose()
    rhs = arb_mat([[-1] for _ in rows])
    sol = mat.solve(rhs)
    assert len(nodes) == 122 + len(codes)
    assert all(sol[i, 0] > 0 for i in range(len(rows)))
    value = sol[len(nodes), 0] * (arb(s) / 8) ** arb(a) / arb(a + 1).gamma()
    for i, t in sorted(enumerate(nodes), key=lambda p: p[1]):
        if s <= t <= s * Q(3, 2):
            load = sol[i, 0] * (arb(t) / 2).exp()
            print(f"v = {float(t/s):.10f}  dual weight = {float(load):.6g}")
    return value


def main():
    nodes = list(map(Q, json.loads((HERE / "nodes.json").read_text())))
    upper = base.rational(json.loads((HERE / "result.json").read_text())["upper"])
    lower = base.rational("0.00002058383767659")
    value = evaluate(nodes)
    assert arb(lower) < value < arb(upper)
    assert (upper - lower) * 50000 < upper
    print(
        "PASS  fixed degree-121 radial program has less than 0.002% room for improvement"
    )


if __name__ == "__main__":
    main()
