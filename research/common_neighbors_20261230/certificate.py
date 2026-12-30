"""Verification of charged triangles, weighted edge bounds and radial conditions."""

from decimal import Decimal

from flint import arb
from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from flint import fmpq_poly as Poly

from moments import bounds, edge


def ceiling(x):
    assert x > 0
    e = 17 - Decimal(str(float(x))).adjusted()
    k = int((x * 10**e).upper().ceil().unique_fmpz())
    upper = str(Decimal(k).scaleb(-e))
    assert x < arb(edge.compact.base.rational(upper))
    return upper


def matrices(data, lattice):
    k = data["plane"]
    powers = k["powers"]
    R = Q(k["radius"])
    assert 1 < R < 2 and len(powers) >= 2 and powers == sorted(set(powers))
    assert all(type(p) is int and p > 0 for p in powers)
    blocks = [Matrix([list(map(Q, row)) for row in A]) for A in k["A"]]
    assert len(blocks) >= 2
    for A in blocks:
        assert A.nrows() == A.ncols() == len(powers) and A == A.transpose()
        for j in range(1, len(powers) + 1):
            assert Matrix([r[:j] for r in A.tolist()[:j]]).det() > 0
    if lattice:
        m = len(powers)
        blocks = [b for a in blocks for b in (a, Matrix(m, m))][:-1]
    return R, powers, blocks


def geometry(n, data, lattice):
    assert data["dimension"] == n and n >= 3
    R, powers, blocks = matrices(data, lattice)
    coeff = edge.harmonic.angular(n, blocks, False)
    modes = ("positive",) if lattice else ("negative", "positive")
    nodes = [
        edge.harmonic.signs(
            edge.harmonic.inequality(R, powers, coeff, mode, False), mode
        )
        for mode in modes
    ]
    _, poly = edge.adjusted(n, R, powers, blocks, coeff, edge.prices(data["prices"]))
    nodes.append(edge.harmonic.signs(poly, "triangle"))
    edge.positive_triangle(n, R, powers, blocks, data["positive_triangle"])
    return (R, powers, blocks), nodes


def surcharge(n, data, geom, stage):
    R, powers, _ = geom
    prof = data["profile"]
    prices = edge.prices(data["prices"])
    shapes = set()
    for a, k, t, L in prof["caps"]:
        assert (a, k) not in shapes and type(L) is int and L >= 0 and Q(t) > 0
        shapes.add((a, k))
    assert shapes == prices.keys()
    if stage == 0:
        M = edge.envelope(n, R, powers[0], prof)
    else:
        expected = bounds(n, R, powers[0], prof, stage)
        assert expected == prof["caps"]
        M = {(a, k): Q(t) * Poly([2, -1]) ** L for a, k, t, L in expected}
    return sum(
        M[key] * cost(Poly([R / (R - 1), -1 / (R - 1)])) for key, cost in prices.items()
    )


def check(n, data, lattice):
    if not data["prices"]:
        assert "profile" not in data and "positive_triangle" not in data
        val, cells = edge.harmonic.check(n, data, lattice)
    else:
        geom, nodes = geometry(n, data, lattice)
        extra = surcharge(n, data, geom, 2)
        val, counts = edge.radial(n, data, *geom, extra, lattice=lattice)
        cells = (*counts, *nodes)
    return ceiling(val), "/".join(map(str, cells))
