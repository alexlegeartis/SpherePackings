"""Rebuild or check the 1–48D lattice-only lower-bound catalog."""
import argparse
from decimal import Decimal, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from math import factorial, isqrt, prod
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DEST = ROOT / "LATTICE_LOWER_BOUNDS_1_48.md"
PACK = "research/quaternary_29_30_20261122"
B29 = "research/bacher26_layers_20261212"
SLIP = "research/bacher_slip_29_30_20261122"
E7 = "research/e7_hermitian35_20261123"
E7L38 = "research/e7_lattice38_20261123"
TRI38 = "research/e7_triangular38_20261212"
E7L37 = "research/e7_37_section_20261123"
L31 = "research/cheng_sloane_lattice31_20261125"
D6E7 = "research/e7_d6_lattice34_20261125"
LIFT35 = "research/e7_d6_nonradical_lift35_20261125"
COHN = "https://cohn.mit.edu/sphere-packing/"
# Historical external references, not mutable comparison rows on the live table.
EXTERNAL_SOURCES = {
    29: ("B29 — Bacher (1996)", "https://doi.org/10.1007/S002220050180"),
    30: ("Q30 — Quebbemann (1984)", "https://doi.org/10.1112/S0025579300010731"),
    31: ("Q31 — Quebbemann (1984)", "https://doi.org/10.1112/S0025579300010731"),
    33: ("Q33 — Elkies, in Conway–Sloane (1999), p. xx", "https://neilsloane.com/doc/splag.html"),
    34: ("Q34 — Elkies, in Conway–Sloane (1999), p. xx", "https://neilsloane.com/doc/splag.html"),
    35: ("B35 — Nebe–Sloane catalogue", "https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html"),
    36: ("KP36 — Kschischang–Pasupathy (1992)", "https://doi.org/10.1109/18.119683"),
    37: ("D37 — Conway–Sloane (1999), p. xxxvii", "https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html"),
    38: ("Dorofeev–Sun–Wang (2026), Table 1", "https://arxiv.org/html/2607.20359v4#S1.T1"),
}
EXTERNAL_FACTOR_OVERRIDES = {36: [[2, "18"], [3, "-10"]]}  # KP36, not our metric-deformation lattice
LABELS = {29: "1/sqrt(2)", 30: "1"}
METHODS = {29: "Section of quaternary-code lattice", 30: "Quaternary-code lattice"}


def atan_interval(q):
    n = 45
    s = sum(F((-1)**k, (2*k + 1)*q**(2*k + 1)) for k in range(n))
    return s - F(1, (2*n + 1)*q**(2*n + 1)), s


def pi_interval():
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    return 16*a - 4*d, 16*b - 4*c


def ball_squared(n, pi):
    if n % 2 == 0:
        return pi**n / factorial(n//2)**2
    return 2**(n+1) * pi**(n-1) / prod(range(1, n+1, 2))**2


def density_squared(factors):
    value = F(1)
    for a, b in factors:
        e = 2 * F(b)
        assert a > 0 and e.denominator == 1
        value *= F(a)**e.numerator
    return value


def center_formula(factors):
    return " * ".join(
        str(a) if b == "1" else f"{a}^{b}" if F(b).denominator == 1 else f"{a}^({b})"
        for a, b in factors
    ) or "1"


def floor_sqrt(lo, hi, digits=14):
    """Return a decimal floor, checked by exact squaring at both endpoints."""
    assert 0 < lo <= hi
    if lo == hi == 1:
        return "1"
    with localcontext() as c:
        c.prec = 100
        s = (Decimal(lo.numerator) / Decimal(lo.denominator)).sqrt()
        unit = Decimal(10)**(s.adjusted() + 1 - digits)
        floor = s.quantize(unit, rounding=ROUND_FLOOR)
    assert F(floor)**2 <= lo <= hi < F(floor + unit)**2
    return f"{floor:.{digits-1}e}"


def render():
    inp = json.loads((HERE / "cohn_inputs.json").read_text())
    rows = inp["rows"]
    assert [r[0] for r in rows] == list(range(1, 49))
    c36_sq = F(16777216, 3176523)**2
    assert density_squared(rows[35][1]) == c36_sq

    proofs = json.loads((ROOT / PACK / "results.json").read_text())["rows"]
    predecessor = {r["dimension"]: F(r["center_density_squared"])
                   for r in json.loads((ROOT / SLIP / "results.json").read_text())["rows"]}
    improvements = {r["dimension"]: r for r in proofs}
    assert set(improvements) == LABELS.keys()
    hermitian = json.loads((ROOT / E7 / "results.json").read_text())
    assert hermitian["status"] == "PASS"
    e7_rows = {r["dimension"]: r for r in hermitian["rows"]}
    assert set(e7_rows) == set(range(34, 38))
    lift = json.loads((ROOT / E7L38 / "results.json").read_text())
    assert lift["status"] == "PASS" and lift["kind"] == "explicit lattice"
    assert lift["dimension"] == 38
    sec37 = json.loads((ROOT / E7L37 / "results.json").read_text())
    assert sec37["status"] == "PASS" and sec37["kind"] == "explicit lattice"
    assert sec37["dimension"] == 37 and F(sec37["center_density_squared"]) > F(sec37["preceding_center_density_squared"])
    assert F(sec37["preceding_center_density_squared"]) == F(e7_rows[37]["center_density_squared"])
    assert F(sec37["cohn_center_density_squared"]) == F(e7_rows[37]["preceding_center_density_squared"])
    e7_rows[37] = sec37
    tri = json.loads((ROOT / TRI38 / "results.json").read_text())
    assert tri["status"] == "PASS" and tri["kind"] == "explicit lattice"
    assert tri["dimension"] == 38 and F(tri["center_density_squared"]) == F(4096, 27)
    assert F(tri["preceding_center_density_squared"]) == F(lift["center_density_squared"]) == 128
    assert F(tri["cohn_center_density_squared"]) == F(lift["preceding_center_density_squared"])
    e7_rows[38] = tri
    lift31 = json.loads((ROOT / L31 / "results.json").read_text())
    assert lift31["status"] == "PASS" and lift31["kind"] == "explicit lattice"
    assert lift31["dimension"] == 31
    assert F(lift31["center_density_squared"]) == 2
    d6 = json.loads((ROOT / D6E7 / "results.json").read_text())
    assert d6["status"] == "PASS"
    d6_rows = {r["dimension"]: r for r in d6["rows"]}
    assert set(d6_rows) == {33, 34} and all(r["kind"] == "explicit lattice" for r in d6_rows.values())
    assert F(d6_rows[34]["preceding_center_density_squared"]) == F(e7_rows[34]["center_density_squared"])
    lift35 = json.loads((ROOT / LIFT35 / "results.json").read_text())
    assert lift35["status"] == "PASS" and len(lift35["rows"]) == 1
    lift35 = lift35["rows"][0]
    assert lift35["dimension"] == 35 and lift35["kind"] == "explicit lattice"
    assert F(lift35["preceding_center_density_squared"]) == F(e7_rows[35]["center_density_squared"])
    layers = json.loads((ROOT / B29 / "results.json").read_text())
    assert layers["status"] == "PASS" and layers["kind"] == "explicit lattice"
    assert layers["dimension"] == 29 and F(layers["center_density_squared"]) == F(2, 3)
    assert F(layers["preceding_center_density_squared"]) == F(improvements[29]["center_density_squared"])
    assert F(improvements[29]["preceding_repository_center_density_squared"]) == predecessor[29]
    updates = {29: layers, **e7_rows, 31: lift31, **d6_rows, 35: lift35}
    improvements.update(updates)
    e7_path = {n: {37:E7L37,38:TRI38}.get(n,E7) for n in e7_rows}
    update_paths = {29: B29, **e7_path, 31: L31, 33: D6E7, 34: D6E7, 35: LIFT35}
    pi_lo, pi_hi = pi_interval()
    t = ["""# Lattice sphere-packing lower bounds, dimensions 1–48

[Companion lattice-only catalog for 49D–96D](LATTICE_LOWER_BOUNDS_49_96.md).

These are densities attained by **lattice packings**. A genuinely nonlattice
union of translates does not qualify. The gain column uses the older named
external construction, not the live Cohn table (which may now list our work).
The [22 November source snapshot](research/lattice_lower_bounds_1_48_20261122/cohn_inputs.json)
is retained unchanged for provenance. The [live 1–48D lattice table](research/cohn_listing_20261128/) was checked again on 28 November 2026 (Moscow time). The [unrestricted lower-bound catalog](LOWER_BOUNDS_1_96.md)
is separate. This table does not claim optimality or exhaustive priority.

## Improvements over named historical lattice comparisons

| Dimension | Historical center density / source | New exact center density | Occupied density (lower bound) | Gain vs. historical lattice | Construction |
|---:|---|---:|---:|---:|---|
""".rstrip()]
    for n, factors, ref in rows:
        if n not in improvements:
            continue
        r = improvements[n]
        old = density_squared(factors)
        new = F(r["center_density_squared"])
        if n in updates:
            assert old == F(r.get("cohn_center_density_squared", r["preceding_center_density_squared"])) < new
            method, expression, package = r["method"], r["center_density"], update_paths[n]
        else:
            assert old == F(r["cohn_lattice_center_density_squared"])
            assert old < predecessor[n] == F(r["preceding_repository_center_density_squared"]) < new
            assert new == F(r["cohn_unrestricted_center_density_squared"])
            method, expression, package = METHODS[n], LABELS[n], PACK
        assert new == F(r["minimum_squared"], 4)**n / F(r["gram_determinant"])
        occupied = floor_sqrt(new*ball_squared(n, pi_lo), new*ball_squared(n, pi_hi))
        external_factors = EXTERNAL_FACTOR_OVERRIDES.get(n, factors)
        external_sq = density_squared(external_factors)
        assert external_sq <= old < new
        q = 10**8 * new/external_sq
        pct = isqrt(q.numerator//q.denominator)-10000
        if F((2*pct+20001)**2, 4*10**8) <= new/external_sq:
            pct += 1
        gain_display = f"{pct//100}.{pct%100:02d}%"
        label, url = EXTERNAL_SOURCES[n]
        source = f"`{center_formula(external_factors)}` · [{label}]({url})"
        t.append(f"| {n} | {source} | **`{expression}`** | **{occupied}** | **{gain_display}** | [{method}]({package}/) |")
    t.append("""
The 29D A3 layers improve the [previous 29D lattice](research/quaternary_29_30_20261122/)
by 15.47%. The [unrestricted 29D packing](research/vardy28_stack29_20261122/)
has center density 1. In 30D the quaternary-code lattice matches T30
and improves the [shifted Bacher lattice](research/bacher_slip_29_30_20261122/)
by 28.09%.

The 31D parity-corrected binary-code lattice improves the listed Q31 lattice
and matches the repository’s existing unrestricted lower bound.

The 38D triangular lift improves the [previous 38D lattice](research/e7_lattice38_20261123/)
and the [periodic packing](research/e7_periodic38_20261123/) by 8.87%.
The 37D construction is a primitive section of that previous 38D lattice.
In 36D the historical comparison is KP36. The separate gain over our earlier
[metric-deformation lattice](constructions/dim36/) is 51.47%.

## Full 1–48D catalog

For a lattice with shortest nonzero vector of length `2r` and Gram matrix
`G`, the center density is `r^n/sqrt(det(G))`. The occupied density is the
center density times the unit-ball volume `pi^(n/2)/Gamma(1+n/2)`. Decimal
occupied densities below are rounded downward. Source numbers point to the
construction references in the pinned Cohn table, as listed on the review date.

| Dimension | Exact center density | Occupied density (lower bound) | Construction or source |
|---:|---:|---:|---|
""".rstrip())
    # Keep reference numbers synchronized with the 28 November citation update.
    refs = json.loads((HERE.parent / "cohn_listing_20261128/snapshot.json").read_text())["lattice_table"]
    for n, factors, ref in rows:
        if n not in improvements and ref is not None:
            ref = int(refs[str(n)][1][0])
        sq, expression = density_squared(factors), center_formula(factors)
        source = f"[Cohn, ref. {ref}]({COHN}#{ref})" if ref is not None else "Integer lattice"
        if n in updates:
            r = updates[n]
            sq = F(r["center_density_squared"])
            expression = f"**`{r['center_density']}`**"
            source = f"[{r['method']}]({update_paths[n]}/) (improves the historical external comparison)"
        elif n in improvements:
            sq = F(improvements[n]["center_density_squared"])
            expression = f"**`{LABELS[n]}`**"
            source = f"[{METHODS[n]}]({PACK}/) (improves the historical external comparison)"
        elif n == 36:
            expression = "`16777216/3176523`"
            source = "[Metric deformation](constructions/dim36/) (already listed by Cohn)"
        else:
            expression = f"`{expression}`"
        floor = floor_sqrt(sq*ball_squared(n, pi_lo), sq*ball_squared(n, pi_hi))
        t.append(f"| {n} | {expression} | {floor} | {source} |")
    t.append(f"""
## Reproduce

[Source factors and reference numbers](research/lattice_lower_bounds_1_48_20261122/cohn_inputs.json)
record the lattice-only table as read on 22 November. Run
`python3 research/lattice_lower_bounds_1_48_20261122/verify_table.py` to check
this catalog (add `--write` to rebuild it). This checks density arithmetic
with rational enclosures of π; it does not re-prove the source packings.
For the new lattices, run `python3 {PACK}/verify.py` and
`python3 {E7}/verify.py` (with `basis.py` for the four Gram determinants).
Run `python3 {B29}/verify.py` to enumerate the full 29D lattice through its minimum.
Run `python3 {TRI38}/verify.py` for the triangular lift in 38D.
The 37D section package replays the earlier coupled lift and checks the section basis.
The 31D package `python3 {L31}/verify.py` checks the binary-code lift.
""".rstrip())
    return "\n".join(t) + "\n"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    result = render()
    if a.write:
        DEST.write_text(result, encoding="utf-8")
    elif DEST.read_text(encoding="utf-8") != result:
        raise SystemExit("Lattice lower-bound catalog is out of date")
    print("PASS: 48 lattice rows, nine gains against the listed values")


if __name__ == "__main__":
    main()
