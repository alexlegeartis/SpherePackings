"""Proof checks for triangle interactions charged to their common edges."""

import sys
from functools import lru_cache
from itertools import pairwise
from math import lcm
from pathlib import Path

from flint import arb, arb_poly, ctx, fmpz_mpoly_ctx
from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from flint import fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "weighted_lines_20261230"
sys.path[1:1] = [str(PREVIOUS), str(HERE.parent / "natural_upper_20261230")]
import compact
import harmonic

if not __debug__:
    raise RuntimeError("Enable assertions to verify the certificates.")


@lru_cache(None)
def basis(n, k):
    t = Poly([0, 1])
    z = [Poly([1]), t]
    for j in range(1, k):
        z.append(((2 * j + n - 2) * t * z[-1] - j * z[-2]) / (j + n - 2))
    return z


def count(n, h, ell, weights):
    """Spherical code bound in ambient dimension n, inner products <= 1-1/(2h)."""
    assert n >= 3 and h > 0 and ell in (0, 1) and weights
    assert all(type(a) is int for a in weights)
    t = Poly([0, 1])
    z = basis(n, 2 * len(weights))
    g = sum(a * b for a, b in zip(weights, z))
    F = (t - 1 + 1 / (2 * h)) * (1 + t) ** ell * g * g
    v = F(1)
    assert v > 0
    for i in range(F.degree(), 0, -1):
        a = F[i] / z[i][i]
        assert a >= 0
        F -= a * z[i]
    assert F.degree() == 0 and F[0] > 0
    return int((v / F[0]).floor())


def layers(p, a, k, length):
    """Step majorant of (r s)^p (1-(r+s)/2)^a (r-s)^(2k) by average radius."""
    assert all(type(u) is int and u >= 0 for u in (a, k))
    w = [Q(0)] * (length + 1)
    for i in reversed(range(length)):
        lo, hi = Q(i, length), Q(i + 1, length)
        A = (1 - lo) ** 2
        # Maximize (A-t)^p (4t)^k for 0 <= t <= hi^2.
        t = min(hi**2, A * k / (p + k))
        weight = (A - t) ** p * (4 * t) ** k * hi**a
        w[i] = max(weight, w[i + 1])
    return w


def envelope(n, R, p, profile):
    """Bound the weighted number of common neighbors for every short edge."""
    m = profile["m"]
    assert type(m) is int and m > 0 and m % 4 == 0 and (m * R).q == 1
    length = int(m * (R - 1))
    steps = (length + 3) // 4
    first = 3 * m // 4
    counts = {}
    for key, (ell, weights) in profile["tab"].items():
        j = int(key)
        counts[j] = count(n + 1, Q(j, m), ell, weights)
    out = {}
    for a, k, scale, L in profile["caps"]:
        C = Q(scale)
        assert C > 0 and type(L) is int and L >= 0 and (a, k) not in out
        w = layers(p, a, k, length)
        for i in range(steps):
            upper = sum(
                (x - y) * counts[first + j + 1 - i]
                for j, (x, y) in enumerate(pairwise(w))
            )
            assert upper <= C * (1 - Q(min(length, 4 * (i + 1)), m)) ** L
        out[a, k] = C * Poly([2, -1]) ** L
    return out


def prices(terms):
    """Nonnegative polynomials on the unit interval in the normalized taper."""
    u = Poly([0, 1])
    out = {}
    for a, k, i, j, power, shift, mass in terms:
        assert all(type(t) is int and t >= 0 for t in (a, k, i, j, power))
        assert i >= 1 and power % 2 == 0 and Q(mass) > 0
        out.setdefault((a, k), Poly([]))
        out[a, k] += Q(mass) * u**i * (1 - u) ** j * (u - Q(shift)) ** power
    assert out
    return out


def radial(n, data, R, powers, blocks, surcharge, *, lattice=False):
    """Test both rays and the full interval including the common-edge cost."""
    ctx.prec = 896
    m = len(powers)
    y = Matrix([[Q(x)] for x in data["y"]])
    mass, C, s = map(Q, (data["mass"], data["C"], data["s0"]))
    assert y.nrows() == m and min(mass, C, s) > 0
    assert (y.transpose() * blocks[0].inv() * y)[0, 0] == C * mass
    features = [Poly([R / (R - 1), -1 / (R - 1)]) ** i for i in powers]
    even = sum(blocks[::2], Matrix(m, m))
    odd = sum(blocks[1::2], Matrix(m, m))
    v = Poly([0, 1])
    expr = sum(y[i, 0] * g for i, g in enumerate(features))
    expr += mass * sum(
        (even[i, j] + v * odd[i, j]) * g * h
        for i, g in enumerate(features)
        for j, h in enumerate(features)
    )
    allowance = arb_poly((-2 if lattice else -4) * (expr + mass * surcharge))
    derivative = allowance.derivative()

    def cap(x):
        shift = arb_poly([x.mid(), 1])
        delta = x - x.mid()
        return allowance(shift)(delta), derivative(shift)(delta)

    P, H = compact.base.polynomials(n, list(map(Q, data["laguerre"])))
    assert P(0) > 0 and H(0) > 0
    rays = compact.ray(H, Q(0), n) + compact.ray(-P, s * R, n)
    pairs = compact.base.pair(P, s, Q(1), cap, Q(1), R)
    a = arb(n) / 2
    density = arb((P(0) + C) / H(0)) * (arb(s) / 8) ** a / (a + 1).gamma()
    return density, (rays, pairs)


def adjusted(n, R, powers, blocks, coeff, b):
    """Return old and adjusted polynomials with the sign convention of harmonic.py."""
    old = harmonic.inequality(R, powers, coeff, "triangle", False)
    x, y, z = fmpz_mpoly_ctx.get(("x", "y", "z")).gens()
    p, q = int(R.p), int(R.q)
    a, d, h = [p - (p - q) * u for u in (x, x * y, x * y * z)]
    degree = len(blocks) - 1
    # Recover the exact common scale from the leading term of the last harmonic.
    scale = coeff[0, 0][-1] / (blocks[-1][0, 0] * basis(n, degree)[-1][degree])
    assert scale > 0 and scale.q == 1
    factor = int(scale) * 2 * q * (4 * a * d * h) ** (degree // 2)
    denom = lcm(*(int(poly.denom()) * 2**a for (a, k), poly in b.items()))
    base = powers[0]
    allowance = 0
    for (a, k), poly in b.items():

        def charge(r, s, u, a=a, k=k, poly=poly):
            cost = sum(
                int(t * (denom // 2**a)) * u**i
                for i, t in enumerate(poly.coeffs())
                if t
            )
            return cost * (2 - r - s) ** a * (r - s) ** (2 * k)

        allowance += charge(x, x * y, x * y * z) + z**base * charge(x, x * y * z, x * y)
        allowance += (y * z) ** base * charge(x * y, x * y * z, x)
    return old, denom * old + factor * allowance


def positive_triangle(n, R, powers, blocks, point):
    """Check a strict violation of the previous cyclic sign by direct evaluation."""
    sides = list(map(Q, point))
    assert len(sides) == 3 and all(1 <= t < R for t in sides)
    total = Q(0)
    for i in range(3):
        v, w, d = sides[i:] + sides[:i]
        a, b = (R - v) / (R - 1), (R - w) / (R - 1)
        prod = (v + w - d) / 2
        assert prod**2 < v * w
        for j, A in enumerate(blocks):
            z = basis(n, len(blocks) - 1)[j]
            value = sum(
                z[k] * prod**k / (v * w) ** (k // 2) for k in range(j % 2, j + 1, 2)
            )
            total += value * sum(
                A[u, l] * a**p * b**q
                for u, p in enumerate(powers)
                for l, q in enumerate(powers)
            )
    assert total > 0
    return total


def check(n, data):
    assert data["dimension"] == n and n >= 3
    k = data["plane"]
    R, powers = Q(k["radius"]), k["powers"]
    assert 1 < R < 2 and len(powers) >= 2 and powers == sorted(set(powers))
    assert all(type(p) is int and p > 0 for p in powers)
    blocks = [Matrix([list(map(Q, row)) for row in A]) for A in k["A"]]
    assert len(blocks) >= 2
    for A in blocks:
        assert A.nrows() == A.ncols() == len(powers) and A == A.transpose()
        for j in range(1, len(powers) + 1):
            assert Matrix([r[:j] for r in A.tolist()[:j]]).det() > 0
    profile = data["profile"]
    M = envelope(n, R, powers[0], profile)
    b = prices(data["prices"])
    assert b.keys() == M.keys()
    surcharge = sum(
        M[key] * cost(Poly([R / (R - 1), -1 / (R - 1)])) for key, cost in b.items()
    )
    value, counts = radial(n, data, R, powers, blocks, surcharge)
    coeff = harmonic.angular(n, blocks, False)
    nodes = [
        harmonic.signs(harmonic.inequality(R, powers, coeff, mode, False), mode)
        for mode in ("negative", "positive")
    ]
    _, poly = adjusted(n, R, powers, blocks, coeff, b)
    nodes.append(harmonic.signs(poly, "triangle"))
    positive_triangle(n, R, powers, blocks, data["positive_triangle"])
    return value, (len(profile["tab"]), *counts, *nodes)
