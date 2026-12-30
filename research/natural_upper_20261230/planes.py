"""Lattice line kernels with several radial powers and class counts."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys
from flint import arb, arb_poly, ctx, fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Poly

import compact

ARCHIVE = "bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6"


def geometry(n, R, powers, blocks, archive):
    """Use the exact tensor Bernstein routine in the pinned Zubrilina archive."""
    assert __debug__ and sha256(archive.read_bytes()).hexdigest() == ARCHIVE
    package = str(archive.resolve()) + "/p"
    if package not in sys.path:
        sys.path.insert(0, package)
    import free_plane_geometry as plane
    assert str(plane.__file__) == package + "/free_plane_geometry.py"
    m, count = len(powers), len(blocks)
    assert 2 <= m <= 5 and 1 < R and R**2 < 3 and count > 1
    assert all(type(p) is int and p > 0 for p in powers)
    assert powers[1] > powers[0]
    assert all(p == powers[0]+j*(powers[1]-powers[0]) for j, p in enumerate(powers))
    for block in blocks:
        assert block.ncols() == block.nrows() == m and block == block.transpose()
        for size in range(1, m+1):
            for ix in combinations(range(m), size):
                assert Matrix([[block[i, j] for j in ix] for i in ix]).det() >= 0
    assert blocks[0].det() > 0
    k = dict(n=n, radius=str(R), powers=powers, co=["1"]*count, q=str(count),
             B=[[[str(x*count**2) for x in row] for row in b.tolist()] for b in blocks])
    nodes = []
    for mode in ("cap", "triangle"):
        proof = plane.signs(k, mode, limit=12000)
        assert proof["status"] == "PASS", (n, mode, proof)
        nodes.append(proof["nodes"])
    return nodes


def class_limit(n, h):
    """Rank bound on the number of long lines of norm squared at most 2+h."""
    assert 0 < h < 1
    beta = h/(2+h)
    assert n*beta**2 < 1
    return int((n*(1-beta**2)/(1-n*beta**2)).floor())


def check(n, record, archive):
    assert record["dimension"] == n and n >= 3
    k = record["plane"]
    R, powers = Q(k["radius"]), k["powers"]
    blocks = [Matrix([list(map(Q, row)) for row in b]) for b in k["A"]]
    nodes = geometry(n, R, powers, blocks, archive)
    ctx.prec = 896
    m = len(powers)
    y = Matrix([[Q(x)] for x in record["y"]])
    mass, C, s = map(Q, (record["mass"], record["C"], record["s0"]))
    assert y.nrows() == m and C > 0 and mass > 0 and s > 0
    assert (y.transpose() * blocks[0].inv() * y)[0, 0] == C*mass
    features = [Poly([R/(R-1), -1/(R-1)])**i for i in powers]
    D = sum(blocks, Matrix(m, m))
    correction = sum(-2*y[i, 0]*v for i, v in enumerate(features))
    correction -= sum(2*mass*D[i, j]*v*u for i, v in enumerate(features)
                      for j, u in enumerate(features))
    p = arb_poly(correction)
    dp = p.derivative()
    z = list(map(Q, record["laguerre"]))
    assert len(z) >= 2
    P, H = compact.base.polynomials(n, z)
    assert P(0) > 0 and H(0) > 0
    prices = [(Q(int(h), 1000), Q(v)) for h, v in record["prices"].items()]
    ends = {Q(1), R}
    for h, price in prices:
        assert 0 <= h < 1 and price > 0
        ends.update([2-h, Q(2), 2+h])
    edges = sorted(ends)
    rays = compact.ray(H, Q(0), n) + compact.ray(-P, s*edges[-1], n)
    pairs = 0
    for lo, hi in zip(edges, edges[1:]):
        x = (lo+hi)/2
        allowance = Q(0)
        for h, price in prices:
            if x < 2-h:
                allowance += price
            elif 2 <= x < 2+h:
                allowance += price/class_limit(n, h)
        amount = arb(allowance/(2*(2**n-1)))

        def cap(v):
            if lo >= R:
                return amount, arb(0)
            shift = arb_poly([v.mid(), 1])
            delta = v-v.mid()
            return amount+p(shift)(delta), dp(shift)(delta)

        pairs += compact.base.pair(P, s, Q(1), cap, lo, hi)
    a = arb(n)/2
    cost = P(0)+C+sum(value for _, value in prices)
    density = arb(cost/H(0))*(arb(s)/8)**a/(a+1).gamma()
    return density, (*nodes, rays, pairs)
