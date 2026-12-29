"""Replay the spherical and Euclidean proofs, then compare strict endpoints."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from nested_counts_37_20261225 import verify as proof
from compact_profiles_20261212.verify import rational
from compact_profiles_20261212 import verify as base
from two_shells_20261225 import verify as two


def read(path):
    return json.loads(path.read_text())


def source(n):
    return HERE.parent / (
        "compact_profiles_20261212" if n in (9, 16) else "two_shells_20261225"
    )


def kernel(n):
    return read(
        (base.HERE if 9 <= n <= 12 else source(n)) / "certificates" / f"d{n}.json"
    )


def references(n):
    previous = next(
        row["density_upper"]
        for row in read(source(n) / "results.json")
        if row["dimension"] == n
    )
    cohn = read(HERE.parent / "cohn_listing_20261225/snapshot.json")[
        "unrestricted_table"
    ][str(n)][0][4]
    if n == 37:
        previous = read(HERE.parent / "nested_counts_37_20261225/result.json")["upper"]
    return previous, cohn


def negative(n, c, hi):
    """Build the exact polynomial and exclude roots on [-1,hi]."""
    t = Poly([0, 1])
    g = [Poly([1]), t]
    for k in range(1, len(c) - 1):
        g.append(((2 * k + n - 2) * t * g[-1] - k * g[-2]) / (k + n - 2))
    P = sum(a * b for a, b in zip(g, c))
    assert P(-1) < 0 and P(hi) < 0
    roots = P.numer().complex_roots()
    assert sum(m for _, m in roots) == P.degree()
    assert all(
        not z.imag.contains(0) or z.real < -1 or z.real > arb(hi) for z, _ in roots
    )
    return P


def independent(n, c, P, R, F, j, r):
    assert type(j) is int and 0 < j < len(R) - 1
    l, d = [list(map(Q, r[x])) for x in ("between", "long")]
    assert len(d) == len(l) >= len(c)
    padded = c + [Q(0)] * (len(d) - len(c))
    assert all(z >= 0 and a * z >= b * b for a, b, z in zip(padded, l, d))
    L = negative(n, l, Q(1, 2))
    Z = negative(n, d, 1 - (1 + R[j]) / (2 * (1 + R[-1])))
    count = two.mixed(P, L, R, F, j, None, outer=Z)
    return count, (l[0], sum(d) / sum(c))


def radial(r, codes, n, old):
    assert len(codes) == len(r["costs"])
    charges = [(tau, M, Q(D)) for (tau, M), D in zip(codes, r["costs"])]
    assert all(D >= 0 for _, _, D in charges)
    assert old["dimension"] == n
    c, R, F = [list(map(Q, old[x])) for x in ("gegenbauer", "knots", "phi")]
    j = old.get("split", len(R))
    mixed = 0
    ctx.prec = 176
    P = base.angular(n, c)
    boxes = base.triangles(P, R, F)
    outer_cost = (1, 1)
    if "long" in r:
        j = r["split"]
        mixed, outer_cost = independent(n, c, P, R, F, j, r)
    elif "split" in old:
        w, k = list(map(Q, old["w"])), Q(old["k"])
        mixed = two.mixed(P, two.cross(n, c, w, k), R, F, j, k)
        outer_cost = (w[0], k * k)
    ctx.prec = 640
    z = list(map(Q, r["laguerre"]))
    assert len(z) in (122, 136) and all(1 < tau < 1 + R[-1] for tau, M, D in charges)
    assert all(x[0] < y[0] for x, y in zip(charges, charges[1:]))
    C, s = Q(r["C"]), Q(r["s0"])
    assert C > 0 and s > 0
    A, H = base.polynomials(n, z)
    assert A(0) > 0 and H(0) > 0
    base.ray(H, 0)
    base.ray(-A, (1 + R[-1]) * s)
    B = arb(sum(c))
    pairs = 0
    for i, (l, u, a, m) in enumerate(base.segments(R, F)):
        linear, quadratic = outer_cost if i >= j else (1, 1)
        for lo, hi, allowance in proof.intervals(1 + l, 1 + u, charges):

            def cap(x):
                h = (-a - m * (x - 1)).exp()
                return (
                    h * (2 * linear - quadratic * h) / B + arb(allowance / C),
                    -2 * m * h * (linear - quadratic * h) / B,
                )

            pairs += base.pair(A, s, C, cap, lo, hi)
    cost = sum(D for _, _, D in charges)
    obj = arb((A(0) + C + cost) / H(0))
    density = obj * (arb(s) / 8) ** (arb(n) / 2) / (arb(n) / 2 + 1).gamma()
    center = obj * (arb(s) / (8 * arb.pi())) ** (arb(n) / 2)
    print(
        f"PASS cyclic boxes={boxes} mixed={mixed} pair intervals={pairs} and both infinite rays"
    )
    return density, center


def cap_directory(n, row):
    return proof.HERE if n == 37 and row["file"].startswith("c") else HERE


def replay(row):
    n = row["dimension"]
    previous, cohn = references(n)
    assert (previous, cohn) == (row["previous"], row["cohn"])
    codes = []
    for directory in (HERE, proof.HERE):
        entries = [r for r in row["codes"] if cap_directory(n, r) == directory]
        if entries:
            codes.extend(proof.check_codes(entries, 1, n, directory))
    if n == 9:
        assert not codes
        print("9D uses the published de Laat et al. average degree bound 373.")
        codes = [(Q(1003012, 1000000) ** 2, 373)]
    raw = (HERE / "radial" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == row["radial_sha256"]
    density, center = radial(json.loads(raw), codes, n, kernel(n))
    upper = rational(row["upper"])
    assert 0 < density < arb(upper)
    assert 0 < center < arb(rational(row["center_upper"]))
    assert upper < min(rational(previous), rational(cohn))
    return f"PASS {n}D unrestricted density < {row['upper']}  center density < {row['center_upper']}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", type=int, nargs="*")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = read(HERE / "results.json")
    dims = [row["dimension"] for row in rows]
    assert dims and dims == sorted(set(dims))
    assert set(args.dims) <= set(dims)
    selected = [r for r in rows if not args.dims or r["dimension"] in args.dims]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for report in pool.map(replay, selected):
            print(report, flush=True)
