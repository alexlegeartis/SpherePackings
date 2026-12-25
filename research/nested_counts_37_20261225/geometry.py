"""Distance obstruction for the dual nodes in the innermost 37D neighborhood."""

import json
from flint import fmpq as Q, fmpq_poly as Poly, arb, ctx
from verify import HERE, parameters


def negative_on(P, intervals):
    roots = P.numer().complex_roots()
    assert sum(m for _, m in roots) == P.degree()
    for l, r in intervals:
        assert l <= r and P(l) < 0 and P(r) < 0
        assert all(
            not z.imag.contains(0) or z.real < arb(l) or z.real > arb(r)
            for z, _ in roots
        )


def polynomial(c):
    assert len(c) == 25 and min(c) >= 0 and c[0] > 0
    x = Poly([0, 1])
    g = [Poly([1]), x]
    for j in range(1, len(c) - 1):
        g.append(((2 * j + 35) * x * g[-1] - j * g[-2]) / (j + 35))
    return sum(v * p for v, p in zip(c, g))


def main():
    ctx.prec = 256
    c = list(map(Q, json.loads((HERE / "angles.json").read_text())))
    P = polynomial(c)
    assert P(1) == sum(c)
    s = Q(json.loads((HERE / "radial.json").read_text())["s0"])
    nodes = [
        Q(t) / s for t in json.loads((HERE / "nodes.json").read_text()) if Q(t) > 0
    ]
    assert min(nodes) == 1
    first = json.loads((HERE / "result.json").read_text())["codes"][0]
    _, tau, M = parameters(first)
    assert 1 < tau < Q(100000, 99955)
    cap = 1 - 1 / (2 * tau)
    negative_on(P - 1, [(Q(-1), cap)])
    bands = []
    for w in nodes:
        lo = max(Q(1), w - Q(1, 500))
        hi = min(4 * tau, w + Q(1, 500))
        if lo <= hi:
            bands.append((max(Q(-1), 1 - hi / 2), 1 - lo / (2 * tau)))
    negative_on(P, bands)
    assert sum(c) / c[0] < 16823810
    assert M >= 18000000
    for n, floor in [(18000000, Q(175, 10000)), (M, Q(245, 10000))]:
        assert (n * c[0] - P(1)) / (n - 1) > floor
        print(
            f"PASS  at least {n} near neighbors force more than {float(100*floor):.2f}% of pairs outside the bands"
        )
    print("PASS  at most 16823809 neighbors if all pairs lie inside the bands")


if __name__ == "__main__":
    main()
