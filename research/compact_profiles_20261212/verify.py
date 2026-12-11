"""Standalone proof replay for the compact cyclic profiles.

Only python-flint is required for the 37 Kremer comparisons. The separate
16D check calls the repository's spherical-code verifier, which uses NumPy.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as Poly, arb, arb_poly, ctx

if not __debug__:
    raise RuntimeError("Run without -O or -OO. The proof requires assertions.")

HERE = Path(__file__).resolve().parent
DIMS = tuple(n for n in range(9, 49) if n != 24)
KREMER = tuple(n for n in DIMS if n not in (9, 16))


def rational(text):
    v = Fraction(text)
    return Q(v.numerator, v.denominator)


def polynomials(n, z):
    """Physical and Fourier polynomials in the normalized Laguerre basis."""
    x = Poly([0, 1])
    a = Q(n, 2)
    L = [Poly([1]), 1 - x / a]
    for k in range(1, len(z) - 1):
        L.append(((2 * k + a - x) * L[-1] - k * L[-2]) / (k + a))
    parts = [v * p for v, p in zip(z, L)]
    ev = sum(parts[::2], Poly([]))
    od = sum(parts[1::2], Poly([]))
    return ev + od, ev - od


def ray(P, left):
    """Certify P > 0 on [left, infinity) by isolating every complex root."""
    q = P(Poly([left, 1])).numer()
    assert q[0] > 0 and q.leading_coefficient() > 0
    roots = q.complex_roots()
    assert sum(m for r, m in roots) == q.degree()
    bad = [
        float(r.real.mid()) for r, m in roots if r.imag.contains(0) and not r.real < 0
    ]
    assert not bad, (left, bad)


def pair(P, s, C, cap, lo0, hi0):
    """Verify the closed segment with an interval derivative in local coordinates."""
    # s is the Laguerre argument at minimum distance
    AP = arb_poly([arb(w) for w in P.coeffs()])
    S = arb(s)
    M = arb(C)
    stack = [(lo0, hi0, 0)]
    cnt = 0
    while stack:
        lo, hi, d = stack.pop()
        m = arb((lo + hi) / 2)
        r = arb((hi - lo) / 2)
        v = m + arb(0, r)
        f = AP(arb_poly([m * S, r * S]))
        box = arb(0, 1)
        u = f(box)
        h, hp = cap(v)
        if u < 0 and h > 0:
            cnt += 1
            continue
        if u * (-S * v / 2).exp() < M * h:
            cnt += 1
            continue
        md = f[0] * (-S * m / 2).exp() - M * cap(m)[0]
        deriv = (f.derivative()(box) - r * S * u / 2) * (-S * v / 2).exp() - r * M * hp
        if md + abs(deriv) < 0:
            cnt += 1
            continue
        assert md < 0 and d < 48, (lo, hi, md)
        mid = (lo + hi) / 2
        stack.extend([(lo, mid, d + 1), (mid, hi, d + 1)])
    return cnt


def angular(n, c):
    t = Poly([0, 1])
    g = [Poly([1]), t]
    for k in range(1, len(c) - 1):
        g.append(((2 * k + n - 2) * t * g[-1] - k * g[-2]) / (k + n - 2))
    P = sum((a * b for a, b in zip(g, c)), Poly([]))
    assert c[0] == 1 and min(c) >= 0 and P(1) == sum(c)
    assert P(-1) < 0 and P(Q(1, 2)) < 0
    roots = P.numer().complex_roots()
    assert sum(m for r, m in roots) == P.degree()
    assert all(
        not r.imag.contains(0) or r.real < -1 or r.real > arb(1) / 2 for r, _ in roots
    )
    assert min(P.derivative()(Poly([Q(1, 2), 1])).coeffs()) >= 0
    return P


def segments(R, F):
    assert 0 == R[0] < R[-1] < 1 and F[0] == 0 and len(F) == len(R)
    slope = Q(0)
    for l, r, u, v in zip(R, R[1:], F, F[1:]):
        assert r > l and (v - u) / (r - l) >= slope
        slope = (v - u) / (r - l)
        yield l, r, arb(u - l * slope), arb(slope)


def triangles(P, R, phi):
    """Cover 0 <= x <= z <= R[-1] by rectangles within linear pieces of phi."""
    A = arb_poly([arb(q) for q in P.coeffs()])

    def evalp(t):
        m = t.mid()
        f = A(arb_poly([m, arb(1)]))
        return f(t - m), f.derivative()(t - m)

    pieces = list(segments(R, phi))
    stack = [
        (l, r, a, b, p, q, h, k, 0)
        for l, r, p, q in pieces
        for a, b, h, k in pieces
        if l < b
    ]
    cnt = 0
    while stack:
        l, r, a, b, p, q, h, k, depth = stack.pop()
        # Equal boundary points also belong to diagonal cells.
        if l >= b:
            continue
        r = min(r, b)
        a = max(a, l)
        xm = arb((l + r) / 2)
        zm = arb((a + b) / 2)
        xr = arb((r - l) / 2)
        zr = arb((b - a) / 2)
        x = xm + arb(0, xr)
        z = zm + arb(0, zr)
        U = 1 + x
        W = 1 + z
        u = U.sqrt()
        w = W.sqrt()
        t = (1 + x - z) / (2 * u)
        alpha = (1 + z - x) / (2 * w)
        beta = (1 + x + z) / (2 * u * w)
        T, Tp = evalp(t)
        L, Lp = evalp(alpha)
        H, Hp = evalp(beta)
        f = (-(h + k * z)).exp()
        g = (p + q * x - h - k * z).exp()
        if T + g * L + f * H < 0:
            cnt += 1
            continue
        # Derivatives with x and z independent, including one-sided limits.
        ax = -1 / (2 * w)
        tz = -1 / (2 * u)
        tx = -tz - t / (2 * U)
        az = -ax - alpha / (2 * W)
        bx = 1 / (2 * u * w) - beta / (2 * U)
        bz = 1 / (2 * u * w) - beta / (2 * W)
        dx = Tp * tx + g * (Lp * ax + q * L) + f * Hp * bx
        dz = Tp * tz + g * (Lp * az - k * L) + f * (Hp * bz - k * H)
        ex = abs(dx) * xr
        ez = abs(dz) * zr
        um = (1 + xm).sqrt()
        wm = (1 + zm).sqrt()
        v = A((1 + xm - zm) / (2 * um)) + (
            (p + q * xm - h - k * zm).exp() * A((1 + zm - xm) / (2 * wm))
            + (-h - k * zm).exp() * A((1 + xm + zm) / (2 * um * wm))
        )
        if v + ex + ez < 0:
            cnt += 1
            continue
        assert v < 0 and depth < 65, (xm, zm, v, depth)
        if ex.upper() > ez.upper():
            mid = (l + r) / 2
            stack.extend(
                [
                    (l, mid, a, b, p, q, h, k, depth + 1),
                    (mid, r, a, b, p, q, h, k, depth + 1),
                ]
            )
        else:
            mid = (a + b) / 2
            stack.extend(
                [
                    (l, r, a, mid, p, q, h, k, depth + 1),
                    (l, r, mid, b, p, q, h, k, depth + 1),
                ]
            )
    return cnt


def evaluate(r, n):
    assert r["dimension"] == n and n in DIMS
    c = list(map(Q, r["gegenbauer"]))
    R = list(map(Q, r["knots"]))
    F = list(map(Q, r["phi"]))
    assert len(c) >= 2 and len(F) > 1
    ctx.prec = 176
    P = angular(n, c)
    cnt = triangles(P, R, F)
    ctx.prec = 640
    z = list(map(Q, r["laguerre"]))
    assert len(z) >= 2
    C = Q(r["C"])
    s = Q(r["s0"])
    D = Q(r["count_cost"])
    B = arb(sum(c))
    assert C > 0 and s > 0 and D >= 0
    assert n in (9, 16) or D == 0
    A, H = polynomials(n, z)
    assert A(0) > 0 and H(0) > 0
    ray(H, 0)
    ray(-A, (1 + R[-1]) * s)
    tau, M = {9: (Q(1003012, 1000000) ** 2, 373), 16: (Q(500, 499), 7724)}.get(
        n, (Q(1), 1)
    )
    assert 1 <= tau < 1 + R[-1]
    nr = 0
    for l, u, w, m in segments(R, F):

        def cap(x):
            h = (-w - m * (x - 1)).exp()
            return h * (2 - h) / B + extra, -2 * m * h * (1 - h) / B

        if l + 1 < tau:
            extra = arb(D / (C * M))
            nr += pair(A, s, C, cap, 1 + l, min(tau, 1 + u))
        if 1 + u > tau:
            extra = arb(0)
            nr += pair(A, s, C, cap, max(tau, 1 + l), 1 + u)
    obj = arb((A(0) + C + D) / H(0))
    density = obj * (arb(s) / 8) ** (arb(n) / 2) / (arb(n) / 2 + 1).gamma()
    center = obj * (arb(s) / (8 * arb.pi())) ** (arb(n) / 2)
    return cnt, nr, density, center


def replay(row):
    n = row["dimension"]
    raw = (HERE / "certificates" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    boxes, intervals, density, center = evaluate(json.loads(raw), n)
    bound = rational(row["density_upper"])
    assert 0 < density < arb(bound)
    assert 0 < center < arb(rational(row["center_upper"]))
    assert bound < rational(row["baseline"])
    if n in KREMER:
        assert bound < rational(row["baseline_binary_exact"])
    if n == 16:
        from count16 import verify_count

        verify_count()
    return (
        f"{n:2}D  PASS  density < {row['density_upper']}  "
        f"triangles={boxes}  pairs={intervals}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--kremer",
        action="store_true",
        help="Check just the 37 standalone improvements",
    )
    args = parser.parse_args()
    if args.jobs < 1 or (args.kremer and args.dimensions):
        parser.error("choose a valid job count and a single dimension selection")
    rows = json.loads((HERE / "results.json").read_text())
    assert tuple(r["dimension"] for r in rows) == DIMS
    selection = KREMER if args.kremer else (args.dimensions or DIMS)
    if not set(selection) <= set(DIMS):
        parser.error("choose 9–23 or 25–48")
    selected = [r for r in rows if r["dimension"] in selection]
    if 9 in selection:
        print(
            "9D uses the published average-degree bound 373 (de Laat et al., Table 2).",
            flush=True,
        )
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for line in pool.map(replay, selected):
            print(line, flush=True)
    print(f"PASS  {len(selected)} unrestricted density bounds")


if __name__ == "__main__":
    main()
