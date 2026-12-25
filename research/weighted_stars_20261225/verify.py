"""Replay coupled neighborhood and packing certificates from the repository."""

import argparse
import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from flint import arb, ctx
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212 import verify as base
from contact_layers_20261225 import verify as old
from nested_counts_37_20261225 import verify as counts
from two_shells_20261225 import verify as two
from weighted_stars_20261225 import dual, moments

if not __debug__:
    raise RuntimeError("Enable assertions.")


def checker(directory):
    src = counts.HERE / "calistra/bv3_c11_verifier.c"
    assert sha256(src.read_bytes()).hexdigest() == (
        "2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea"
    )
    exe = Path(directory) / "bv3"
    subprocess.run(
        [
            "cc",
            "-O3",
            "-std=c11",
            "-ffp-contract=off",
            "-fno-fast-math",
            src,
            "-lm",
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


def cap_path(n, file):
    assert file == Path(file).name and file.endswith(".json")
    root = old.HERE if (old.HERE / "caps" / file).is_file() else HERE
    if n == 37 and file.startswith("c"):
        root = counts.HERE
    return root / "caps" / file


def spherical(n, item, exe):
    path = cap_path(n, item["file"])
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == item["sha256"]
    data = json.loads(raw)
    assert data["dim"] == n
    # Only the matrix and distinct-triple checks are needed. The original
    # checker's one-variable test is run too, but gives no input to our score.
    report = subprocess.run(
        [exe, "--cert", path], capture_output=True, text=True, check=False
    )
    assert report.returncode == 0, report.stdout + report.stderr
    for flag in (
        "C11_INDEPENDENT_CHECK PASS",
        f" dim={n} ",
        "exact_rational_ldlt_pd=PASS",
        "3d_domain_T_le_0=PASS",
    ):
        assert flag in report.stdout
    count = None
    if n in dual.FLOOR:
        result = re.search(rf"A_s0\({n}\) <= (\d+)", report.stdout)
        assert result
        count = int(result[1])
        assert count > 0
    return data, count


def angular(n):
    r = old.kernel(n)
    assert r["dimension"] == n
    c, R, F = [list(map(Q, r[x])) for x in ("gegenbauer", "knots", "phi")]
    assert 0 < R[-1] < 1
    ctx.prec = 176
    P = base.angular(n, c)
    boxes = base.triangles(P, R, F)
    j, a, d = len(R) - 1, Q(1), Q(1)
    if n in (12, 16):
        src = old.read(old.HERE / "radial" / f"d{n}.json")
        j = src["split"]
        num, (a, d) = old.independent(n, c, P, R, F, j, src)
        boxes += num
    elif "split" in r:
        j, k = r["split"], Q(r["k"])
        w = list(map(Q, r["w"]))
        boxes += two.mixed(P, two.cross(n, c, w, k), R, F, j, k)
        a, d = w[0], k * k
    return P, sum(c), R, F, j, a, d, boxes


def budget(B, C, R, F, j, stars):
    """Pay each cap's contribution even when neighborhoods overlap."""
    assert stars and C > 0
    paid = arb(0)
    for tau, g0, g1, loss, cost in stars:
        assert 1 < tau < 1 + R[j] and g1 >= g0 > 0 and loss >= 0 and cost >= 0
        _, _, a, m = next(
            seg for seg in base.segments(R, F) if seg[0] <= tau - 1 <= seg[1]
        )
        paid += cost * loss * (2 * (a + m * (tau - 1))).exp()
    ratio = paid * B**2 / C
    assert ratio < 1, ratio
    return ratio


def radial(r, n, B, R, F, j, outer_a, outer_d, stars):
    ctx.prec = 640
    C, s = Q(r["C"]), Q(r["s0"])
    z = list(map(Q, r["laguerre"]))
    assert s > 0 and len(z) >= 2
    A, H = base.polynomials(n, z)
    assert A(0) > 0 and H(0) > 0
    base.ray(H, 0)
    base.ray(-A, s * (1 + R[-1]))
    share = budget(B, C, R, F, j, stars)
    total = 0
    for i, (lo, hi, a, m) in enumerate(base.segments(R, F)):
        lin, quad = (outer_a, outer_d) if i >= j else (1, 1)
        cuts = sorted({1 + lo, 1 + hi} | {t for t, *_ in stars if 1 + lo < t < 1 + hi})
        for left, right in pairwise(cuts):
            T, slope = Q(0), Q(0)
            for tau, g0, g1, _, cost in stars:
                if left < tau:
                    T += cost * g1
                    slope += cost * (g0 - g1) / (tau - 1)

            def cap(x, a=a, m=m, lin=lin, quad=quad, T=T, slope=slope):
                h = (-a - m * (x - 1)).exp()
                value = h * (2 * lin - quad * h) / B + (T + slope * (x - 1)) / C
                deriv = -2 * m * h * (lin - quad * h) / B + slope / C
                return value, deriv

            total += base.pair(A, s, C, cap, left, right)
    obj = arb((A(0) + C + sum(row[-1] for row in stars)) / H(0))
    h = arb(n) / 2
    density = obj * (arb(s) / 8) ** h / (1 + h).gamma()
    center = obj * (arb(s) / (8 * arb.pi())) ** h
    return density, center, total, share


def evaluate(r, exe, comparison=None):
    n = r["n"]
    P, B, R, F, j, a, d, boxes = angular(n)
    stars = []
    codes = []
    for item in r["items"]:
        source, count = spherical(n, item, exe)
        values = moments.allowance(source, item, n, P, R[-1])
        codes.append((values[0], count))
        stars.append((*values, Q(item["cost"])))
    assert all(u[0] < v[0] for u, v in pairwise(stars))
    if n in dual.FLOOR and comparison is not None:
        if n == 37:
            old_codes = next(
                row["codes"]
                for row in old.read(old.HERE / "results.json")
                if row["dimension"] == 37
            )
            assert codes == [
                (1 / (2 * (1 - Q(x["cap"]))), x["count"]) for x in old_codes
            ]
        comparison["note"] = dual.check(n, old.kernel(n), r, codes, comparison)
    den, cen, pairs, share = radial(r, n, B, R, F, j, a, d, stars)
    return den, cen, pairs, share, boxes


def replay(args):
    row, exe = args
    n = row["n"]
    raw = (HERE / "proofs" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    r = json.loads(raw)
    assert r["n"] == n
    den, cen, pairs, share, boxes = evaluate(r, exe, row)
    previous = next(
        t["upper"] for t in old.read(old.HERE / "results.json") if t["dimension"] == n
    )
    assert previous == row["previous"]
    x, y = map(base.rational, (row["upper"], previous))
    assert 0 < den < arb(x) and x < y
    assert 0 < cen < arb(base.rational(row["center_upper"]))
    assert 0 <= 100 * (1 - x / y) - base.rational(row["percent"]) < Q(1, 10**6)
    assert arb(0) < share < 1
    return (
        f"PASS {n}D unrestricted density < {row['upper']}  "
        f"center density < {row['center_upper']}  decrease {row['percent']}%  "
        f"caps {len(r['items'])}  angular boxes {boxes}  radial boxes {pairs}  "
        f"triangle budget used {float(share):.5f}" + row.get("note", "")
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = old.read(HERE / "results.json")
    dims = [r["n"] for r in rows]
    assert dims == [*range(12, 24), *range(25, 49)] and set(args.dims) <= set(dims)
    with tempfile.TemporaryDirectory() as tmp:
        exe = checker(tmp)
        selected = [(r, exe) for r in rows if not args.dims or r["n"] in args.dims]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for line in pool.map(replay, selected):
                print(line, flush=True)


if __name__ == "__main__":
    main()
