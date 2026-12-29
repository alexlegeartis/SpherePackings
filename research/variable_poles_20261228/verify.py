"""Replay variable-pole sphere packing certificates without a solver or network."""

import argparse
import json
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from flint import arb, ctx
from flint import fmpq as Q
from flint import fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212 import verify as base
from contact_layers_20261225 import verify as shells
from variable_poles_20261228 import triangles
from weighted_stars_20261225 import moments
from weighted_stars_20261225 import verify as previous
from weighted_stars_20261225.moments import basis, dot, negative

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

DIMS = [n for n in range(9, 49) if n != 24]
HALF = Q(1, 2)


def gram_input(n, star):
    path = (HERE.parent / star["file"]).resolve()
    assert path.is_relative_to(HERE.parent) and path.suffix == ".json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == star["sha256"]
    h = json.loads(raw)
    if "upper" in h:
        d = len(h["upper"]) - 1
        blocks = []
        for k, rows in enumerate(h["upper"]):
            m = d + 1 - k
            assert list(map(len, rows)) == list(range(m, 0, -1))
            matrix = [[rows[min(i, j)][abs(i - j)] for j in range(m)] for i in range(m)]
            blocks.append({"k": k, "order": m, "entries": matrix})
        # Only b11 and G enter the triple test. Use auxiliary data for
        # the C program's unrelated scalar count. No such count is used.
        b = moments.dyadic(h["b"])
        v = 256 if b >= Q(1, 2**41) else 32 if b >= Q(1, 2**47) else 2
        aux = {
            "b00": [float(2**58).hex(), (0.0).hex()],
            "b01": [float(-v).hex(), (0.0).hex()],
            "b11": h["b"],
        }
        h = {
            "format": "bv3_exact_certificate_v1",
            "dim": n,
            "d_bv": d,
            "s0_hex": h["s0"],
            "b": aux,
            "a": h["aux"],
            "G": blocks,
        }
    assert h["dim"] == n and type(h["dim"]) is int

    # Feed the exact same dyadics to the two arithmetic backends.
    def canonical(x):
        y = float.fromhex(x)
        assert math.isfinite(y)
        return y.hex()

    h["s0_hex"] = canonical(h["s0_hex"])
    for pair in [*h["b"].values(), *h["a"]]:
        assert len(pair) == 2
        pair[:] = map(canonical, pair)
    for block in h["G"]:
        for row in block["entries"]:
            for pair in row:
                assert len(pair) == 2
                pair[:] = map(canonical, pair)
    return h


def check_gram(h, exe):
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "check.json"
        path.write_text(json.dumps(h, separators=(",", ":")) + "\n")
        p = subprocess.run(
            [exe, "--cert", path], check=False, capture_output=True, text=True
        )
    assert p.returncode == 0, p.stdout + p.stderr
    for marker in (
        "C11_INDEPENDENT_CHECK PASS",
        f" dim={h['dim']} ",
        "exact_rational_ldlt_pd=PASS",
        "3d_domain_T_le_0=PASS",
    ):
        assert marker in p.stdout, p.stdout


def pole(h, star):
    n = h["dim"]
    beta, credit = Q(star["beta"]), Q(star["credit"])
    assert beta > 0 and credit >= 0
    b, D, G, Y = moments.radial_diagonal(h)
    a = list(map(Q, star["a"]))
    assert a and min(a) >= 0
    A = dot(a, basis(n, len(a), True)[1:])
    for degree, coeff in star.get("odd", []):
        assert type(degree) is int and degree > 0 and degree % 2 and Q(coeff) >= 0
        A += Q(coeff) * Poly([0, 1]) ** degree
    u = list(map(Q, star["root"]))
    v = list(map(Q, star.get("zero", star["root"])))
    assert len(u) == len(v) == len(Y) + 1
    d = [x - y for x, y in zip(u, v)]

    def bil(x, y):
        return x[0] * y[0] / b + dot(x[1:], [dot(row, y[1:]) for row in G])

    def cross(x):
        return x[0] + dot(x[1:], [dot(row, Y) for row in G])

    N = 1 + A(1) + bil(u, u) / beta
    H = 1 + A(1) + 2 * bil(u, d) / beta
    L = bil(d, d) / beta
    p = 1 + A + beta * D + 2 * cross(u)
    f = beta * D + 2 * cross(d)
    Z = Poly([])
    if "slope" in star or "square" in star:
        # Positive 2x2 matrices in the basis [1, -(1-q)] for each degree.
        assert star["power"] > 0
        S, U = [list(map(Q, star[name])) for name in ("slope", "square")]
        assert len(S) == len(U) == len(a) + 1 and min(U) >= 0
        assert all(x * z >= y * y for x, y, z in zip([Q(1), *a], S, U))
        harmonics = basis(n, len(a), True)
        f += 2 * dot(S, harmonics)
        Z = dot(U, harmonics)
        H += 2 * (sum(S) - Q(star["mass"]) * S[0])
        L += 2 * sum(S) + sum(U)
    return N, H, L, p, f, Z


def corners(p, T, c):
    """Separate convexity reduces a complete unweighted triangle to corners."""
    assert 1 < T <= Q(21, 20)
    l = 1 - T / 2
    g = p.derivative()
    negative(-g.derivative(), l, c)
    negative(4 * g - g.derivative(), l, c)
    ctx.prec = 256
    r = arb(T).sqrt()

    def val(t):
        return sum(arb(x) * t**i for i, x in enumerate(p.coeffs()))

    assert p(HALF) < 0 and p(l) + 2 * val(r / 2) < 0
    assert p(c) + 2 * val(1 / (2 * r)) < 0
    return 3


def bands(star, cut, P, mixed, X, Y, split, largest):
    """Check a step minorant of the negative cyclic sum on mixed triangles."""
    steps = [(Q(x, 1000), Q(y, 10**6)) for x, y in star["band"]]
    a, b = steps[0][0], steps[-1][0]
    assert Q(115, 1000) <= a < b <= Q(164, 1000)
    assert cut < a and 2 * (1 - b) > largest
    assert X[-1] < Q(886, 1000) and X[-1] - (1 - 2 * b) <= Q(165, 1000)
    assert Q(22, 100) < X[split] < 1 - 2 * b and 1 - 2 * a < X[-1]
    segments = list(base.segments(X, Y))
    for l, r, intercept, slope in segments:
        if l < Q(22, 100):
            assert slope < 9
        if r > 1 - 2 * b:
            assert slope > 14
    negative(P.derivative(), a, b)
    for poly in (mixed, mixed.derivative(), 32 * mixed - mixed.derivative()):
        negative(-poly, Q(59, 100), Q(77, 100))
    for (l, price), (r, _) in pairwise(steps):
        assert l < r and price >= 0
        width = (r - l) / 1024
        for i in range(1024):
            t = l + i * width
            z = 1 - 2 * (t + width)
            phi = next(m + s * z for x, y, m, s in segments if x <= z <= y)
            arg = arb((1 - t) / 2).sqrt()
            value = sum(arb(v) * arg**j for j, v in enumerate(mixed.coeffs()))
            assert arb(P(t)) + 2 * value * (-phi).exp() < -price, (t, price)
    return steps


def star_check(h, item, model, largest):
    X, Y, split, B, P, mixed, _outer = model
    c = base.rational(float.fromhex(h["s0_hex"]))
    T = 1 / (2 - 2 * c)
    k = item["power"]
    assert 1 < T < 1 + X[split] and type(k) is int and 0 <= k <= 36
    N, H, L, p, f, Z = pole(h, item)
    cut = (1 - X[-1]) / 2 - Q(1, 10**6)
    credit, M, cost = (Q(item[s]) for s in ("credit", "mass", "cost"))
    assert 0 < cut < 1 - largest / 2 and M > 0 and cost > 0
    steps = []
    if "band" in item:
        steps = bands(item, cut, P, mixed, X, Y, split, largest)
    r = 1 - T ** (-k)
    tests = [p]
    if k:
        tests.append(p - r * f + r * r * Z)
        if Z:
            tests.append(p - r * f / 2)
    for g in tests:
        negative(g + credit * P, -1, cut)
        partition = [(cut, Q(0)), *steps, (HALF, Q(0))]
        for (x, price), (y, _) in pairwise(partition):
            negative(g - credit * price, x, y)
    if k:
        negative(-f, 1 - T / 2, c)
        if Z:
            negative(2 * r * Z - f, 1 - T / 2, c)
        boxes = triangles.certify(p, f, k, T, split=(h["dim"] == 10), z=Z)
    else:
        boxes = corners(p, T, c)
    # phi(v-1) - k log(v) is convex. Its maximum is at an endpoint.
    phi = next(a + m * (T - 1) for l, r, a, m in base.segments(X, Y) if l <= T - 1 <= r)
    ratio = arb(1).max(phi.exp() / T**k)
    charge = credit * cost * (B / M) ** 2 * ratio**2
    return (T, k, cost / M**2, 2 * M - N, H, L, Z(1)), charge, boxes


def angular(w):
    n = w["n"]
    ctx.prec = 192
    X, Y, a, l = [
        list(map(Q, w[key])) for key in ("knots", "phi", "gegenbauer", "between")
    ]
    j = w["split"]
    list(base.segments(X, Y))
    P = base.angular(n, a)
    count, outer = shells.independent(n, a, P, X, Y, j, w)
    count += base.triangles(P, X[: j + 1], Y[: j + 1])
    mixed = dot(l, basis(n, len(l) - 1, True))
    return (X, Y, j, sum(a), P, mixed, outer), count


def radial(w, model, terms, paid):
    ctx.prec = 768
    X, Y, j, B, _P, _mixed, outer = model
    n, s = w["n"], Q(w["s0"])
    C, U, V = map(Q, w["moments"])
    assert s > 0 and min(C, U, V) > 0 and U**2 <= C * V
    assert paid < V, (paid, V)
    z = list(map(Q, w["laguerre"]))
    assert len(z) >= 2
    A, F = base.polynomials(n, z)
    assert A(0) > 0 and F(0) > 0
    base.ray(F, 0)
    base.ray(-A, s * (1 + X[-1]))
    checks = 0
    for i, (l, r, a, m) in enumerate(base.segments(X, Y)):
        alpha, beta = (1, 1) if i < j else outer
        cuts = sorted({1 + l, 1 + r} | {t for t, *_ in terms if 1 + l < t < 1 + r})
        for low, high in pairwise(cuts):
            active = [row for row in terms if low < row[0]]

            def allowance(v, a=a, m=m, alpha=alpha, beta=beta, active=active):
                g = (-a - m * (v - 1)).exp()
                h = (2 * alpha * U - beta * V * g) * g / B
                dh = -2 * m * g * (alpha * U - beta * V * g) / B
                for _, k, d, u, b, c, z3 in active:
                    q = v ** (-k)
                    r = 1 - q
                    value = u + r * (b + r * (z3 * r - c))
                    h += d * q * value
                    dh -= k * d * q * (value - q * (b - 2 * c * r + 3 * z3 * r**2)) / v
                return h, dh

            checks += base.pair(A, s, Q(1), allowance, low, high)
    objective = (A(0) + C + sum(Q(x["cost"]) for x in w["stars"])) / F(0)
    k = arb(n) / 2
    den = arb(objective) * (arb(s) / 8) ** k / (k + 1).gamma()
    center = arb(objective) * (arb(s) / (8 * arb.pi())) ** k
    return den, center, checks


def evaluate(w, exe):
    model, boxes = angular(w)
    data = [(gram_input(w["n"], t), t) for t in w["stars"]]
    largest = max(
        1 / (2 - 2 * base.rational(float.fromhex(h["s0_hex"]))) for h, t in data
    )
    paid = arb(0)
    terms = []
    triangles_checked = 0
    for h, t in data:
        check_gram(h, exe)
        term, amount, ncases = star_check(h, t, model, largest)
        paid += amount
        terms.append(term)
        triangles_checked += ncases
    den, center, count = radial(w, model, terms, paid)
    return den, center, boxes, triangles_checked, count


def control26(w):
    from variable_poles_20261228.control import scalar_lower

    P = base.angular(26, list(map(Q, w["gegenbauer"])))
    cut = (1 - Q(w["knots"][-1])) / 2 - Q(1, 10**6)
    samples = shells.read(HERE / "control26.json")
    assert len(samples) == len(w["stars"]) == 3
    # Check the displayed bounds in PROOF.md as well as the unrounded ratios.
    values = [
        (3765200816, 3735779656, 781),
        (3704398175, 3673136463, 843),
        (3884438096, 3832551474, 1335),
    ]
    for t, nodes, (lo, hi, gain) in zip(w["stars"], samples, values):
        assert t["power"] == 0 and "band" not in t
        h = gram_input(26, t)
        lower = scalar_lower(h, nodes, P, cut, Q(t["credit"]))
        actual = pole(h, t)[0]
        assert Q(lo, 10000) < lower and actual < Q(hi, 10000)
        assert actual < lower * (1 - Q(gain, 100000))


def compare(row):
    upper = base.rational(row["upper"])
    refs = [base.rational(row[k]) for k in ("urban", "previous", "cohn")]
    assert 0 < upper < min(refs)
    assert row["reference"] == (38 if refs[0] < refs[1] else 27)
    assert min(refs) <= refs[2] <= min(refs) + Q(1, 10**16)
    return upper


def replay(args):
    from variable_poles_20261228 import exterior

    row, exe, sp2 = args
    n = row["n"]
    upper = compare(row)
    if n < 9:
        assert Q(row["exterior_ppm"]) == exterior.P[n]
        _, (a, b), _ = exterior.replay(n, sp2)
        assert 0 < exterior.density(n) < arb(upper)
        details = f"exterior={exterior.P[n]} ppm, short={a}, other={b}"
    else:
        raw = (HERE / "proofs" / f"d{n}.json").read_bytes()
        assert sha256(raw).hexdigest() == row["sha256"]
        w = json.loads(raw)
        assert type(w["n"]) is int and w["n"] == n
        value, center, a, b, c = evaluate(w, exe)
        assert 0 < value < arb(upper)
        assert 0 < center < arb(base.rational(row["center_upper"]))
        details = (
            f"angular={a}, star tests={b}, radial={c}, center < {row['center_upper']}"
        )
        if n == 26:
            control26(w)
            details += ", three all-degree scalar controls"
    return f"PASS {n}D  density < {row['upper']}  {details}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", type=int, nargs="*")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--sp2", type=Path, help="include 5D to 7D using a local sp2 checkout"
    )
    args = parser.parse_args()
    rows = shells.read(HERE / "results.json")
    assert [r["n"] for r in rows] == [5, 6, 7, *DIMS]
    allowed = [r["n"] for r in rows if args.sp2 or r["n"] >= 9]
    if args.jobs < 1 or not set(args.dims) <= set(allowed):
        parser.error(
            "Choose a positive job count and supported dimensions. 5–7 require --sp2."
        )
    selection = [r for r in rows if r["n"] in (args.dims or allowed)]
    if any(r["n"] < 9 for r in selection):
        print(
            "5–7D use the external crop inequalities documented in EXTERIOR.md.",
            flush=True,
        )
    with tempfile.TemporaryDirectory() as work:
        exe = previous.checker(work) if any(r["n"] >= 9 for r in selection) else None
        tasks = [(r, exe, args.sp2) for r in selection]
        with ProcessPoolExecutor(max_workers=min(len(tasks), args.jobs)) as pool:
            for message in pool.map(replay, tasks):
                print(message, flush=True)
    print(
        f"PASS {len(tasks)} strict comparisons, including "
        f"{sum(r['reference'] == 38 for r in selection)} Urban rows."
    )


if __name__ == "__main__":
    main()
