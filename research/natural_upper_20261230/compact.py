"""Whole-domain verifier for radial functions and compact profile certificates."""
import sys
from pathlib import Path

from flint import arb, arb_poly, ctx, fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Poly

from inputs import power_geometry

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compact_profiles_20261212 import verify as base
from two_shells_20261225 import verify as shells

if not __debug__:
    raise RuntimeError("Enable assertions for the proofs.")


def lines(n, c):
    """The even zonal polynomial only needs a sign on [0,1/2]."""
    assert len(c) >= 3 and c[0] == 1 and min(c) >= 0 and not any(c[1::2])
    t = Poly([0, 1])
    a, b, p = Poly([1]), t, Poly([1])
    for j in range(1, len(c) - 1):
        a, b = b, ((2*j+n-2)*t*b - j*a) / (j+n-2)
        p += c[j+1]*b
    assert p(1) == sum(c) and p(0) < 0 and p(Q(1, 2)) < 0
    roots = p.numer().complex_roots()
    assert sum(m for _, m in roots) == p.degree()
    assert all(not z.imag.contains(0) or z.real < 0 or z.real > arb(1)/2 for z, _ in roots)
    assert min(p.derivative()(Poly([Q(1, 2), 1])).coeffs()) >= 0
    return p


def ray(p, start, n):
    """Split a positive half-line using t = 1+2x and t = 1/(1+2x)."""
    assert p(start) > 0 and p.leading_coefficient() > 0
    degree = p.degree()
    step = arb_poly([1, 2])
    initial = arb_poly(p)(arb_poly([arb(start), arb(n)]))
    pending = [(initial, 0)]
    count = 0
    while pending:
        f, depth = pending.pop()
        assert depth < 64 and f.degree() == degree
        coeff = f.coeffs()
        assert coeff[0] > 0 and coeff[-1] > 0
        if all(x > 0 for x in coeff):
            count += 1
        else:
            pending.extend(((f(step), depth+1), (arb_poly(coeff[::-1])(step), depth+1)))
    return count


def profile(n, record, lattice):
    k = record["kernel"]
    c, x, f = [list(map(Q, k[field])) for field in ("gegenbauer", "knots", "phi")]
    assert len(c) > 1 and len(x) > 1
    ctx.prec = 256
    p = lines(n, c) if lattice else base.angular(n, c)
    triangles = base.triangles(p, x, f)
    split = len(x)
    if "split" in k:
        assert not lattice and type(k["split"]) is int
        split = k["split"]
        w, r = list(map(Q, k["w"])), Q(k["k"])
        other = shells.cross(n, c, w, r)
        triangles += shells.mixed(p, other, x, f, split, r)
    t = Q(record["amplitude"])
    assert t > 0
    norm = sum(c) * (2 if lattice else 1)

    def test(P, s, C):
        total = 0
        for i, (l, h, a, slope) in enumerate(base.segments(x, f)):
            u, v = (1, 1) if i < split else (w[0], r*r)

            def cap(y):
                g = t * (-a - slope*(y-1)).exp()
                return g*(2*u - v*g)/norm, -2*slope*g*(u-v*g)/norm

            total += base.pair(P, s, C, cap, 1+l, 1+h)
        return total

    return 1+x[-1], test, triangles


def power(record):
    """Rebuild the special three-feature kernel of general 51D."""
    k = power_geometry()
    assert k["dimension"] == 51 and k["powers"] == [6, 10, 14] and Q(k["R"]) == Q(19, 13)
    blocks = [Matrix([list(map(Q, row)) for row in b]) for b in k["B"]]
    c, q = list(map(Q, k["co"])), Q(k["q"])
    assert len(c) == len(blocks) == 30 and sum(c) == q and c[0] == 1 and min(c) > 0
    w = Q(record["kernel_weight"])
    y = Matrix([[Q(t)] for t in record["origin"]])
    assert w > 0 and y.nrows() == 3
    assert (y.transpose() * blocks[0].inv() * y)[0, 0] == w * Q(record["C"])
    D = sum((a*b for a, b in zip(c, blocks)), Matrix(3, 3))
    features = [Poly([Q(19, 6), -Q(13, 6)])**i for i in k["powers"]]
    correction = sum(-2*y[i, 0]*v/q for i, v in enumerate(features))
    correction -= sum(w*D[i, j]*v*u/q**2 for i, v in enumerate(features)
                      for j, u in enumerate(features))

    def test(P, s, C):
        p = arb_poly(correction)
        dp = p.derivative()

        def cap(v):
            shift = arb_poly([v.mid(), 1])
            delta = v-v.mid()
            return p(shift)(delta), dp(shift)(delta)

        return base.pair(P, s, 1, cap, Q(1), Q(19, 13))

    return Q(19, 13), test, 53227


def check(n, record, lattice):
    assert record["dimension"] == n and n >= 3
    C, s = Q(record["C"]), Q(record["s0"])
    z = list(map(Q, record["laguerre"]))
    assert len(z) > 1 and C > 0 and s > 0
    if n == 51 and not lattice:
        end, test, triangles = power(record)
    else:
        end, test, triangles = profile(n, record, lattice)
    ctx.prec = max(800, 3*len(z)+192)
    P, H = base.polynomials(n, z)
    assert H(0) > 0 and P(0) > 0
    rays = ray(H, Q(0), n) + ray(-P, s*end, n)
    pairs = test(P, s, C)
    a = arb(n)/2
    delta = arb((P(0)+C)/H(0))*(arb(s)/8)**a/(a+1).gamma()
    return delta, (triangles, rays, pairs)
