"""Finite dual certificates for radial optimization with fixed angular matrices."""

from flint import arb, arb_mat, ctx
from flint import fmpq as Q
from flint import fmpq_mat as Matrix


def dual(controls, previous, proof):
    """Certify a lower limit on a class of *upper bound formulas*."""
    assert __debug__ and controls and not previous["prices"]
    control = controls[0]
    n = control["dimension"]
    s = Q(control["s0"])
    degree = len(proof["nodes"]) - 1
    assert n == previous["dimension"] and s == Q(previous["s0"])
    assert degree in (len(previous["laguerre"]) - 1, 151)
    assert proof["class"] == "cone"
    cases = [*controls, previous]
    for case in cases:
        assert not case["prices"] and n == case["dimension"] and s == Q(case["s0"])
        assert len(case["laguerre"]) <= degree + 1
    nodes, floor = proof["nodes"], Q(proof["floor"])
    assert len(nodes) == degree + 1 and s > 0 and floor > 0
    ctx.prec = 1056
    a = arb(n) / 2
    rows, physical = [], []
    for j, (side, t) in enumerate(nodes):
        point = Q(t)
        assert side in (0, 1) and point >= (0 if side else s)
        x = arb(point)
        b = [arb(1), 1 - x / a]
        for i in range(1, degree):
            b.append(((2 * i + a - x) * b[-1] - i * b[-2]) / (i + a))
        if side:
            b = [-v if i % 2 == 0 else v for i, v in enumerate(b)]
        z = arb(Q(2) ** (-int(point * Q(72, 100))))
        rows.append([u * z for u in b])
        if not side:
            physical.append((j, point / s, (x / 2).exp() * z))
    q = arb(floor) * (a + 1).gamma() / (arb(s) / 8) ** a
    rhs = arb_mat([[(-1) ** i * q - 1] for i in range(degree + 1)])
    weights = arb_mat(rows).transpose().solve(rhs)
    assert all(v > 0 for v in weights.entries())
    R = Q(control["plane"]["radius"])
    powers = control["plane"]["powers"]
    m = len(powers)
    gsum = arb_mat(m, 1)
    terms = []
    for j, v, c in physical:
        if v < R:
            g = Matrix([[((R - v) / (R - 1)) ** i] for i in powers])
            w = c * weights[j, 0]
            terms.append((v, g, w))
            gsum += arb_mat(g) * w
    for data in cases:
        k = data["plane"]
        assert Q(k["radius"]) == R and k["powers"] == powers
        blocks = [Matrix([list(map(Q, row)) for row in A]) for A in k["A"]]
        even = sum(blocks[::2], Matrix(m, m))
        odd = sum(blocks[1::2], Matrix(m, m))
        dsum = sum(
            w * arb((g.transpose() * (even + v * odd) * g)[0, 0]) for v, g, w in terms
        )
        assert dsum > (gsum.transpose() * arb_mat(blocks[0]) * gsum)[0, 0]
    return floor
