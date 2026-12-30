"""Finite floors for the degree-151 radial objective with a fixed angular kernel."""

from flint import arb, arb_mat, ctx
from flint import fmpq as Q
from flint import fmpq_mat as Matrix


def system(n, s, nodes, floor):
    assert __debug__ and s > 0 and floor > 0
    ctx.prec = 1056
    a = arb(n) / 2
    rows, physical = [], []
    for j, (side, t) in enumerate(nodes):
        point = Q(t)
        assert side in (0, 1) and point >= (0 if side else s)
        x = arb(point)
        b = [arb(1), 1 - x / a]
        for i in range(1, 151):
            b.append(((2 * i + a - x) * b[-1] - i * b[-2]) / (i + a))
        if side:
            b = [-v if i % 2 == 0 else v for i, v in enumerate(b)]
        z = arb(Q(2) ** (-int(point * Q(72, 100))))
        rows.append([u * z for u in b])
        if not side:
            physical.append((j, point / s, (x / 2).exp() * z))
    q = arb(floor) * (a + 1).gamma() / (arb(s) / 8) ** a
    rhs = arb_mat([[(-1) ** i * q - 1] for i in range(152)])
    return rows, physical, rhs


def margin(physical, weights, geom, extra, lattice):
    R, powers, blocks = geom
    m = len(powers)
    gsum = arb_mat(m, 1)
    dsum = arb(0)
    even = sum(blocks[::2], Matrix(m, m))
    odd = sum(blocks[1::2], Matrix(m, m))
    for j, v, c in physical:
        if v < R:
            g = Matrix([[((R - v) / (R - 1)) ** i] for i in powers])
            w = c * weights[j, 0]
            gsum += arb_mat(g) * w
            dsum += w * arb((g.transpose() * (even + v * odd) * g)[0, 0] + extra(v))
    return dsum - (gsum.transpose() * arb_mat(blocks[0]) * gsum)[0, 0] / (
        2 if lattice else 1
    )


def dual(n, s, proof, geom, extra, lattice=False):
    nodes = proof["nodes"]
    floor = Q(proof["floor"])
    assert len(nodes) == 152
    rows, physical, rhs = system(n, s, nodes, floor)
    weights = arb_mat(rows).transpose().solve(rhs)
    assert all(v > 0 for v in weights.entries())
    assert margin(physical, weights, geom, extra, lattice) > 0
    return floor
