"""Rigorous replay of one- and two-shell bounds. Run without -O."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from bisect import bisect_right
from flint import fmpq as Q, fmpq_poly as Poly, arb, arb_poly, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212 import verify as base


def cross(n, c, w, k):
    """Check the harmonic Gram matrices and the mixed polynomial on [-1, 1/2]."""
    assert len(w) == len(c) and k > 0 and all(abs(v) <= k for v in w)
    t = Poly([0, 1])
    g = [Poly([1]), t]
    for i in range(1, len(c) - 1):
        g.append(((2 * i + n - 2) * t * g[-1] - i * g[-2]) / (i + n - 2))
    P = sum(a * b * v for a, b, v in zip(g, c, w))
    assert P(-1) < 0 and P(Q(1, 2)) < 0
    roots = P.numer().complex_roots()
    assert sum(m for _, m in roots) == P.degree()
    assert all(
        not r.imag.contains(0) or r.real < -1 or r.real > arb(1) / 2 for r, _ in roots
    )
    return P


def mixed(short, between, R, F, j, k, outer=None):
    """Prove the cyclic sign when exactly one or two sides are long."""
    assert 0 < j < len(R) - 1
    b = R[j]

    def phi(x):
        assert 0 <= x <= R[-1]
        i = min(bisect_right(R, x), len(R) - 1)
        return F[i - 1] + (x - R[i - 1]) * (F[i] - F[i - 1]) / (R[i] - R[i - 1])

    A = arb_poly(short)
    B = arb_poly(between)
    D = arb_poly(outer) if outer is not None else None

    def val(p, y):
        m = y.mid()
        return p(arb_poly([m, 1]))(y - m).upper()

    cnt = 0
    for case in [1, 2]:
        stack = [(Q(0), b if case == 1 else R[-1], Q(0), R[-1], 0)]
        while stack:
            l, r, a, d, depth = stack.pop()
            r = min(r, d)
            a = max(a, l)
            # Minimum feasible scale over this box, relaxed to the far corner.
            T = max(Q(1), (1 + b) / (1 + (d if case == 1 else r)))
            if T * (1 + a) > 1 + R[-1] or (case == 1 and T * (1 + l) > 1 + b):
                continue
            # The cosine extrema occur at opposite corners (beta at like corners).
            ul, ur, wa, wd = [arb(1 + y) for y in (l, r, a, d)]
            t = ((1 + ul - wd) / (2 * ul.sqrt())).union((1 + ur - wa) / (2 * ur.sqrt()))
            alpha = ((1 + wa - ur) / (2 * wa.sqrt())).union(
                (1 + wd - ul) / (2 * wd.sqrt())
            )
            beta = ((ul + wa - 1) / (2 * (ul * wa).sqrt())).union(
                (ur + wd - 1) / (2 * (ur * wd).sqrt())
            )
            # Enclose Y + D * Z from above, discarding a negative last term.
            Y = val(B, alpha)
            Z = (
                val(B, beta)
                if case == 1
                else (k * k * val(A, beta) if D is None else val(D, beta))
            )
            if not Z < 0:
                Y += arb(phi(T - 1) - phi(T * (1 + l) - 1)).exp() * Z
            # The global sign of the first polynomial suffices in this case.
            if Y < 0:
                cnt += 1
                continue
            X = val(A if case == 1 else B, t)
            # Otherwise use A <= 1, sharpened when the axes are separated.
            if r < a:
                Y *= arb(phi(T * (1 + r) - 1) - phi(T * (1 + a) - 1)).exp()
            if X + Y < 0:
                cnt += 1
                continue
            assert depth < 69, (case, l, r, a, d, float(l), float(a), float(X + Y))
            if r - l > d - a:
                m = (l + r) / 2
                stack.extend([(l, m, a, d, depth + 1), (m, r, a, d, depth + 1)])
            else:
                m = (a + d) / 2
                stack.extend([(l, r, a, m, depth + 1), (l, r, m, d, depth + 1)])
    return cnt


def evaluate(r, n):
    assert 10 <= n <= 96 and n not in (16, 24) and r["dimension"] == n
    assert Q(r["count_cost"]) == 0
    c, R, F, z = [
        list(map(Q, r[x])) for x in ("gegenbauer", "knots", "phi", "laguerre")
    ]
    assert min(len(c), len(R), len(z)) >= 2
    ctx.prec = 176
    P = base.angular(n, c)
    boxes = base.triangles(P, R, F)
    extra = 0
    if "split" in r:
        j = r["split"]
        k = Q(r["k"])
        w = list(map(Q, r["w"]))
        S = cross(n, c, w, k)
        extra = mixed(P, S, R, F, j, k)
    else:
        assert "k" not in r and "w" not in r
        j = len(R)
    ctx.prec = 640
    C, s = Q(r["C"]), Q(r["s0"])
    assert C > 0 and s > 0
    A, H = base.polynomials(n, z)
    assert A(0) > 0 and H(0) > 0
    base.ray(H, 0)
    base.ray(-A, (1 + R[-1]) * s)
    B = arb(sum(c))
    pairs = 0
    for i, (l, u, a, m) in enumerate(base.segments(R, F)):
        linear, quadratic = (w[0], k * k) if i >= j else (1, 1)

        def cap(x):
            h = (-a - m * (x - 1)).exp()
            return (
                h * (2 * linear - quadratic * h) / B,
                -2 * m * h * (linear - quadratic * h) / B,
            )

        pairs += base.pair(A, s, C, cap, 1 + l, 1 + u)
    obj = arb((A(0) + C) / H(0))
    density = obj * (arb(s) / 8) ** (arb(n) / 2) / (arb(n) / 2 + 1).gamma()
    center = obj * (arb(s) / (8 * arb.pi())) ** (arb(n) / 2)
    return density, center, boxes, extra, pairs


def replay(row):
    n = row["dimension"]
    raw = (HERE / "certificates" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    density, center, boxes, extra, pairs = evaluate(json.loads(raw), n)
    bound = base.rational(row["density_upper"])
    assert 0 < density < arb(bound)
    assert 0 < center < arb(base.rational(row["center_upper"]))
    if n <= 48:
        source = json.loads(
            (HERE.parent / "cohn_listing_20261225" / "snapshot.json").read_text()
        )
        assert row["reference"] == source["unrestricted_table"][str(n)][0][4]
    assert bound < base.rational(row["reference"])
    return f"{n:2}D PASS  density < {row['density_upper']}  triangles={boxes} mixed={extra} pairs={pairs}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = json.loads((HERE / "results.json").read_text())
    dims = [r["dimension"] for r in rows]
    assert dims == sorted(set(dims))
    if args.jobs < 1 or set(args.dimensions) - set(dims):
        parser.error("Choose a positive job count and dimensions from results.json")
    selected = [
        r for r in rows if not args.dimensions or r["dimension"] in args.dimensions
    ]
    assert selected
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for line in pool.map(replay, selected):
            print(line, flush=True)
    print(f"PASS  {len(selected)} unrestricted density bounds")


if __name__ == "__main__":
    main()
