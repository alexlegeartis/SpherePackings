"""Exact signs for power-weighted triangles with a displaced pole."""

from functools import cache
from math import comb, isqrt, lcm

from flint import fmpz_mat, fmpz_mpoly_ctx


@cache
def translate(n):
    # Coefficient map for X -> 1 + x.
    return fmpz_mat([[comb(j, i) for j in range(n + 1)] for i in range(n + 1)])


@cache
def bernstein(n):
    # Unnormalized Bernstein coefficients, or X -> x/(1+x) times (1+x)^n.
    return fmpz_mat(
        [
            [comb(n - j, i - j) if i >= j else 0 for j in range(n + 1)]
            for i in range(n + 1)
        ]
    )


def expansion(p, f, k, d, z):
    """Clear (2uv)^d * 2(uv)^(2k) times a common rational denominator."""
    ctx = fmpz_mpoly_ctx.get(("u", "v"))
    u, v = ctx.gens()
    den = lcm(int(p.denom()), int(f.denom()), int(z.denom()))
    P, F = (p * den).numer(), (f * den).numer()
    Z = (z * den).numer()
    total = ctx.constant(0)
    lengths = [ctx.constant(1), u, v]
    for i, a in enumerate(lengths):
        b, c = lengths[i - 1], lengths[i - 2]
        num = b * b + c * c - a * a
        div = 2 * b * c
        # The correction factor is 1 - (b^(-2k) + c^(-2k))/2.
        h = (u * v) ** (2 * k)
        sub = 2 * h - (a * c) ** (2 * k) - (a * b) ** (2 * k)
        both = 2 * (h - (a * c) ** (2 * k) - (a * b) ** (2 * k) + a ** (2 * k))
        piece = ctx.constant(0)
        power = ctx.constant(1)
        for j in range(d, -1, -1):
            piece = piece * num + power * (2 * P[j] * h - F[j] * sub + Z[j] * both)
            power *= div
        total += a ** (2 * k + d) * piece
    return total, den


def matrices(p, f, k, t, split=False, degree=None, z=None):
    """Return sign-equivalent matrices on the entire sorted triangle."""
    assert 1 < t < 2 and type(k) is int and k >= 0
    if z is None:
        z = 0 * p
    d = max(p.degree(), f.degree(), z.degree()) if degree is None else degree
    assert max(p.degree(), f.degree(), z.degree()) <= d
    poly, den = expansion(p, f, k, d, z)
    m, h = 3 * d + 4 * k, 4 * d + 6 * k
    a = fmpz_mat(m + 1, m + 1)
    for (i, j), val in poly.to_dict().items():
        assert i + j <= h and max(i, j) <= m
        a[i, j] = val
    a = translate(m) * a * translate(m).transpose()
    # Cover 1 <= u <= v <= sqrt(t) by u=1+r*x*y, v=1+r*x on [0,1]^2.
    scale = 2**16
    step = isqrt(int(t * scale**2)) + 1 - scale
    assert step > 0 and (step + scale) ** 2 > t * scale**2
    b = fmpz_mat(h + 1, m + 1)
    for l in range(h + 1):
        weight = step**l * scale ** (h - l)
        for i in range(max(0, l - m), min(l, m) + 1):
            b[l, i] = weight * a[i, l - i]
    z = bernstein(h) * b * bernstein(m).transpose()
    pieces = [bernstein(h) * z, translate(h) * z] if split else [z]
    return pieces, den


def certify(p, f, k, t, split=False, z=None):
    blocks, _ = matrices(p, f, k, t, split, z=z)
    for block in blocks:
        assert all(x < 0 for x in block.entries()), "triangle sign"
    return sum(block.nrows() * block.ncols() for block in blocks)
