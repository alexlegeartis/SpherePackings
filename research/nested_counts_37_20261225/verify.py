"""Replay the 37-dimensional count certificates, cyclic kernel and radial signs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from flint import fmpq as Q, arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212 import verify as base
from two_shells_20261225 import verify as two

if not __debug__:
    raise RuntimeError("Run without -O or -OO")


def parameters(row, n=37, directory=HERE):
    """Recover the exact code cap from the checker's hexadecimal input."""
    path = directory / "caps" / row["file"]
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    data = json.loads(raw)
    assert data["dim"] == n and (n != 37 or data["d_bv"] == 24)
    cap = base.rational(float.fromhex(data["s0_hex"]))
    assert cap == Q(row["cap"]) and Q(1, 2) < cap < Q(3, 4)
    assert type(row["count"]) is int and row["count"] > 0
    tau = 1 / (2 * (1 - cap))
    assert 1 < tau < 2
    return path, tau, row["count"]


def check_codes(rows, jobs, n=37, directory=HERE):
    src = HERE / "calistra" / "bv3_c11_verifier.c"
    assert (
        sha256(src.read_bytes()).hexdigest()
        == "2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea"
    )
    codes = [parameters(r, n, directory) for r in rows]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "bv3"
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

        def check(code):
            path, tau, count = code
            report = subprocess.run(
                [exe, "--cert", path, "--expect-int", str(count)],
                capture_output=True,
                text=True,
            )
            assert (
                report.returncode == 0
                and "C11_INDEPENDENT_CHECK PASS" in report.stdout
                and f" dim={n} " in report.stdout
            ), (report.stdout + report.stderr)
            return f"PASS {path.name}  v < {tau}  count <= {count}"

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for line in pool.map(check, codes):
                print(line, flush=True)
    return [(tau, count) for path, tau, count in codes]


def intervals(l, u, charges):
    """Each jump is checked on both closed pieces. At the jump use the outer cap."""
    cuts = [l] + [tau for tau, _, _ in charges if l < tau < u] + [u]
    for left, right in zip(cuts, cuts[1:]):
        yield left, right, sum((D / M for tau, M, D in charges if left < tau), Q(0))


def radial(r, codes):
    old = json.loads(
        (HERE.parent / "two_shells_20261225" / "certificates" / "d37.json").read_text()
    )
    assert len(codes) == len(r["costs"]) > 0
    charges = [(tau, M, Q(D)) for (tau, M), D in zip(codes, r["costs"])]
    assert all(D >= 0 for _, _, D in charges)
    c, R, F, w = [list(map(Q, old[x])) for x in ("gegenbauer", "knots", "phi", "w")]
    k = Q(old["k"])
    j = old["split"]
    ctx.prec = 176
    P = base.angular(37, c)
    boxes = base.triangles(P, R, F)
    mixed = two.mixed(P, two.cross(37, c, w, k), R, F, j, k)
    ctx.prec = 640
    z = list(map(Q, r["laguerre"]))
    assert len(z) == 122 and 1 < charges[0][0] and charges[-1][0] < 1 + R[-1]
    assert all(x[0] < y[0] for x, y in zip(charges, charges[1:]))
    C, s = Q(r["C"]), Q(r["s0"])
    assert C > 0 and s > 0
    A, H = base.polynomials(37, z)
    assert A(0) > 0 and H(0) > 0
    base.ray(H, 0)
    base.ray(-A, (1 + R[-1]) * s)
    B = arb(sum(c))
    pairs = 0
    for i, (l, u, a, m) in enumerate(base.segments(R, F)):
        linear, quadratic = (w[0], k * k) if i >= j else (1, 1)
        for lo, hi, allowance in intervals(1 + l, 1 + u, charges):

            def cap(x):
                h = (-a - m * (x - 1)).exp()
                return (
                    h * (2 * linear - quadratic * h) / B + arb(allowance / C),
                    -2 * m * h * (linear - quadratic * h) / B,
                )

            pairs += base.pair(A, s, C, cap, lo, hi)
    cost = sum(D for _, _, D in charges)
    obj = arb((A(0) + C + cost) / H(0))
    density = obj * (arb(s) / 8) ** (arb(37) / 2) / (arb(37) / 2 + 1).gamma()
    center = obj * (arb(s) / (8 * arb.pi())) ** (arb(37) / 2)
    print(
        f"PASS cyclic boxes={boxes} mixed={mixed} pair intervals={pairs} and both infinite rays"
    )
    return density, center


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    result = json.loads((HERE / "result.json").read_text())
    codes = check_codes(result["codes"], args.jobs)
    raw = (HERE / "radial.json").read_bytes()
    assert sha256(raw).hexdigest() == result["radial_sha256"]
    density, center = radial(json.loads(raw), codes)
    upper = base.rational(result["upper"])
    assert 0 < density < arb(upper)
    assert 0 < center < arb(base.rational(result["center_upper"]))
    previous = next(
        row
        for row in json.loads(
            (HERE.parent / "two_shells_20261225" / "results.json").read_text()
        )
        if row["dimension"] == 37
    )
    assert (
        upper
        < base.rational(previous["density_upper"])
        < base.rational(previous["reference"])
    )
    print(
        f"PASS 37D unrestricted density < {result['upper']}  center density < {result['center_upper']}"
    )


if __name__ == "__main__":
    main()
