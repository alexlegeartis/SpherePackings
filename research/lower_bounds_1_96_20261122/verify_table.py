"""Rebuild the source-attributed 1–96 packing lower-bound table."""

import argparse
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "mw92_extensions_20261122"))
from verify_mw92 import display_floor, pi_interval, unit_ball_squared


def data(relative_path):
    return json.loads((ROOT / relative_path).read_text())


def source_link(evidence):
    if not evidence.startswith("https://"):
        assert (ROOT / evidence.split("#")[0]).exists(), evidence
    return evidence


def build_candidates():
    """Return the exact squared center-density bounds before display rounding."""
    candidates = defaultdict(list)

    def add(n, squared_density, label, evidence, digits=None):
        candidates[n].append((Fraction(squared_density), label, source_link(evidence), digits))

    cohn = json.loads((HERE / "cohn_inputs.json").read_text())
    assert [row["dimension"] for row in cohn["rows"]] == list(range(1, 49))
    for row in cohn["rows"]:
        n = row["dimension"]
        center_squared = Fraction(1)
        for base, raw in row["center_density_factors"]:
            exponent = 2*Fraction(raw)
            assert exponent.denominator == 1
            center_squared *= Fraction(base)**int(exponent)
        label = "Cohn’s literature table"
        if n == 36:
            audit = data("constructions/dim36/result.json")
            label = "Contact-preserving metric deformation"
            source = "constructions/dim36/README.md"
            assert center_squared == Fraction(2**24, 3**3*7**6)**2
            assert audit["dimension"] == 36
            assert center_squared == Fraction(audit["center_density"])**2
        else:
            source = cohn["source"] + "#data"
        add(n, center_squared, label, source)

    # Kummer's exact replay bounds 2/h between consecutive 24-place decimals.
    snapshot = data("research/cohn_listing_20261225/snapshot.json")
    cells, refs = snapshot["unrestricted_table"]["26"]
    assert refs[0] == "30" and cells[1].endswith("…") and cells[2] == "8"
    kummer = Fraction(578481961128931346848716, 10**24)
    assert Fraction(cells[1][:-1]) < kummer < Fraction(cells[1][:-1])+Fraction(1,10**16)
    assert kummer**2 > max(x[0] for x in candidates[26])
    add(26, kummer**2, "Kummer (2026), eight translates",
        "research/kummer26_20261225/README.md", "2.697477615603716753412e-4")

    # Constructed with 72(N-1)+1 centers in the axial supercell.
    n_layers = 14_784_265_480
    center_squared = (72 + Fraction(1, n_layers - 1))**2
    center_squared *= (1 - Fraction(1, 4 * 1182**4))**11 / 2**22
    assert center_squared > max(x[0] for x in candidates[11])
    add(11, center_squared, "Witt-derived phase-slip packing",
        "research/witt11_phase_slip_20261127/PHASE_SLIP_11D.md", "6.6238027009816747e-2")

    add(11, Fraction(577, 16384)**2, "Cohn’s alternating Witt slabs (2026)",
        "https://cohn.mit.edu/sphere-packing/#9", "6.63530235844709e-2")

    # Exact center density 25/(384*sqrt(3)) from the verified 14D stack.
    add(14, Fraction(25**2, 3*384**2), "Triangular Hamming–Witt stack",
        "constructions/dim14/README.md", "2.25251000858823e-2")

    package = "research/vardy28_stack29_20261122"
    for row in data(f"{package}/results.json")["rows"]:
        assert row["dimension"] == 29 and row["kind"] == "explicit nonlattice periodic"
        add(row["dimension"], row["center_density_squared"],
            "Alternating Vardy-type layers", f"{package}/README.md")

    package = "research/vardy30_shear31_20261123"
    row = data(f"{package}/verification.log")
    assert row["dimension"] == 31 and row["status"] == "PASS"
    add(31, row["squared_center_density"], "Order-four Vardy-type shear", f"{package}/README.md")

    package = "research/e7_hermitian35_20261123"
    proof = data(f"{package}/results.json")
    assert proof["status"] == "PASS"
    for row in proof["rows"]:
        n = row["dimension"]
        assert n in (34, 35, 36, 37)
        new = Fraction(row["center_density_squared"])
        assert new == Fraction(row["minimum_squared"], 4)**n / int(row["gram_determinant"])
        assert new > Fraction(row["preceding_center_density_squared"]) == candidates[n][0][0]
        add(n, new, row["method"], f"{package}/README.md")

    package = "research/e7_d6_lattice34_20261125"
    d6 = data(f"{package}/results.json")
    assert d6["status"] == "PASS" and {r["dimension"] for r in d6["rows"]} == {33, 34}
    for row in d6["rows"]:
        n = row["dimension"]
        assert row["kind"] == "explicit lattice"
        new = Fraction(row["center_density_squared"])
        assert new == Fraction(row["minimum_squared"], 4)**n / int(row["gram_determinant"])
        add(n, new, row["method"], f"{package}/README.md", row["occupied_density_floor"])

    package = "research/e7_d6_nonradical_lift35_20261125"
    lift35 = data(f"{package}/results.json")
    assert lift35["status"] == "PASS" and len(lift35["rows"]) == 1
    row = lift35["rows"][0]
    assert row["dimension"] == 35 and row["kind"] == "explicit lattice"
    new = Fraction(row["center_density_squared"])
    assert new == Fraction(row["minimum_squared"], 4)**35 / int(row["gram_determinant"])
    assert new > Fraction(row["preceding_center_density_squared"]) == max(x[0] for x in candidates[35])
    add(35, new, row["method"], f"{package}/README.md", row["occupied_density_floor"])

    package = "research/e7_37_section_20261123"
    sec37 = data(f"{package}/results.json")
    assert sec37["status"] == "PASS" and sec37["kind"] == "explicit lattice"
    assert sec37["dimension"] == 37
    new = Fraction(sec37["center_density_squared"])
    assert new == Fraction(sec37["minimum_squared"], 4)**37 / int(sec37["gram_determinant"])
    assert new > Fraction(sec37["preceding_center_density_squared"]) == max(x[0] for x in candidates[37])
    add(37, new, sec37["method"], f"{package}/README.md")

    package = "research/e7_periodic38_20261123"
    row = data(f"{package}/results.json")
    assert row["dimension"] == 38 and row["status"] == "PASS"
    assert row["kind"] == "explicit nonlattice periodic"
    new = Fraction(row["center_density_squared"])
    assert new == Fraction(row["minimum_squared"], 4)**38 * row["motif_size"]**2 / int(row["period_gram_determinant"])
    assert new > Fraction(row["preceding_center_density_squared"]) == candidates[38][0][0]
    package = "research/e7_lattice38_20261123"
    lattice = data(f"{package}/results.json")
    assert lattice["status"] == "PASS" and lattice["kind"] == "explicit lattice"
    assert lattice["dimension"] == 38
    assert new == Fraction(lattice["center_density_squared"])
    assert new == Fraction(lattice["minimum_squared"], 4)**38 / int(lattice["gram_determinant"])
    add(38, new, lattice["method"], f"{package}/README.md")

    package = "research/e7_triangular38_20261212"
    tri = data(f"{package}/results.json")
    assert tri["status"] == "PASS" and tri["kind"] == "explicit lattice"
    assert tri["dimension"] == 38 and tri["minimum_squared"] == 8
    q = Fraction(tri["center_density_squared"])
    assert q == Fraction(4096, 27) == Fraction(2**38, tri["gram_determinant"])
    assert q > Fraction(tri["preceding_center_density_squared"]) == max(x[0] for x in candidates[38])
    add(38, q, tri["method"], f"{package}/README.md")

    history = data("research/range48_96_20261115/results.json")
    for row in history["rows"]:
        best = row["best_checked"]
        add(row["dimension"], best["density_squared"], best["name"], best["evidence"])

    package = "research/ne64_dual_matching59_20261123"
    row = data(f"{package}/data/results.json")
    assert row["dimension"] == 59 and row["status"] == "PASS" and row["periodic_not_lattice"]
    add(59, row["center_density_squared_floor"], "Ne64 antipode with matched normal", f"{package}/README.md")

    package = "research/packing_binary57_58_20261117"
    for row in data(f"{package}/RESULTS.json")["rows"]:
        add(row["dimension"], row["center_density_squared"], row["method"], f"{package}/README.md")

    package = "research/mw56_depth8_split_20261128"
    for n, tail_det, floor in [
        (57, 2, "1.97918629280145573e-11"),
        (58, 3, "8.3736560941400751e-12"),
        (59, 4, "3.7259716151374984e-12"),
    ]:
        add(n, Fraction(5, 2)**n / 29**8 / tail_det,
            "Depth-8 MW56 extension", f"{package}/README.md", floor)

    for n, package, item, label in [
        (78, "packing78_verified", "packing78_independent_20261117/result.json", "Three-fiber MW80 projection"),
        (81, "packing81_verified", "l80_case101_independent_20261117/extension_result.json", "Bachoc–Nebe deep half-coset lattice"),
        (82, "packing82_verified", "l80_case108203_independent_20261117/extension_result.json", "Bachoc–Nebe mixed-depth lattice"),
    ]:
        package = f"research/{package}_20261117"
        row = data(f"{package}/{item}")
        assert row["dimension"] == n
        add(n, row["center_density_squared"], label, f"{package}/README.md")

    package = "research/packing83_85_deep_verified_20261117"
    for n in (83, 84, 85):
        row = data(f"{package}/deep_extension/verified{n}.json")
        assert row["dimension"] == n
        add(n, row["center_density_squared"], "Bachoc–Nebe parity extension", f"{package}/README_DEEP.md")

    add(81, Fraction(7, 2)**81 / (4*41**12), "MW80 half-coset lift",
        "research/mw80_half_coset_81_20261123/README.md")

    package = "research/mw92_small_simplexes_20261122"
    for row in data(f"{package}/verified_results.json"):
        assert row["dimension"] in (86, 87)
        add(row["dimension"], row["center_density_squared"],
            "MW92 projected-simplex packing", f"{package}/README.md", row["occupied_density_floor"])

    package = "research/mw92_87d_six_bank_20261129"
    row = data(f"{package}/witness.json")
    assert row["dimension"] == 87 and len(row["labels"]) == 6
    center_squared = 36 * (Fraction(row["min_squared"]) / 4)**87 / int(row["period_gram_det"])
    add(87, center_squared, "MW92 six-translate projection", f"{package}/README.md", row["occupied_floor"])

    package = "research/l80_a2_section_20261122"
    row = data(f"{package}/results.json")
    assert row["dimension"] == 82
    add(row["dimension"], row["center_density_squared"],
        "A2 section of the 83D Bachoc–Nebe extension", f"{package}/README.md")

    package = "research/packing_release8590_20261117"
    for row in data(f"{package}/RESULTS.json")["rows"]:
        file = row["file"].replace(".json", "_verified.json")
        audit = data(f"{package}/packing_resume_20261117/{file}")
        n = row["dimension"]
        assert audit["dimension"] == n
        add(n, audit["density_squared"], "Correlated MW92 antipode", f"{package}/README.md")

    package = "research/mw92_flags9495_verified_20261117"
    for filename in ("RESULT.json", "RESULT95.json"):
        row = data(f"{package}/{filename}")
        add(row["dimension"], row["center_density_squared"], "MW92 torus offset flags", f"{package}/README.md")

    for package, label in [
        ("p48n_hurwitz_20261122", "Explicit P48n quaternionic lattice"),
        ("uneven_layers55_20261122", "Three unevenly spaced Leterrier54 layers"),
        ("gamma72_leech_layers_20261122", "Explicit Γ72 lattice with Leech-block verification"),
        ("gamma72_depth6_20261122", "Explicit Γ72 half-coset lattice"),
        ("gamma72_tilted_d4_20261122", "Tilted Γ72–D4 lattice"),
        ("gamma72_root_tilt_20261122", "Half-root Γ72–D4 lattice"),
        ("mw92_extensions_20261122", "MW92 extension"),
        ("mw92_order3_dichotomy_20261122", "MW92 order-three lattice dichotomy"),
    ]:
        path = f"research/{package}"
        for row in data(f"{path}/results.json")["rows"]:
            add(row["dimension"], row["center_density_squared"],
                "MW92 nine-translate periodic packing" if row["kind"] == "periodic existence" else label,
                f"{path}/README.md")

    package = "mw92_cfr_taylor13_20261123"
    path = f"research/{package}"
    for row in data(f"{path}/result.json")["rows"]:
        assert row["dimension"] in (93, 94, 95, 96)
        add(row["dimension"], row["center_density_squared"], "MW92 degree-13 covering refinement",
            f"{path}/README.md", row["occupied_density_floor"])

    path = "research/mw92_eisenstein_repair95_20261126"
    row = data(f"{path}/result.json")
    add(95, row["squared_center_density"], "MW92 Eisenstein shear repair",
        f"{path}/README.md", row["occupied_density_lower"])

    path = "research/mw92_paired_cover_9495_20261126"
    for n, row in data(f"{path}/result.json").items():
        assert int(n) in (94, 95)
        add(int(n), row["center_density_squared"], "MW92 paired-cover shear",
            f"{path}/README.md", row["occupied_density_floor"])

    package = "mw92_96_periodic12_20261124"
    path = f"research/{package}"
    row = data(f"{path}/result.json")
    assert row["dimension"] == 96
    add(96, row["center_density_squared"], "MW92 half-phase with twelve colored translates",
        f"{path}/README.md", row["occupied_density_floor"])

    package = "mw92_96_refined_tail_20261125"
    path = f"research/{package}"
    row = data(f"{path}/result.json")
    assert row["dimension"] == 96
    add(96, row["center_density_squared"], "MW92 twelve-color metric refinement",
        f"{path}/README.md", row["occupied_density_floor"])

    for row in data("research/lattice_lower_49_96_20261122/mw92_bare_results.json")["rows"]:
        assert row["kind"] == "audited lattice section"
        add(row["dimension"], row["center_density_squared"], "Primitive MW92 bare lattice section",
            "research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels")

    mw64 = "research/mw64_jet_parity_20261204"
    for n, det, floor in [
        (58, Fraction(147, 16), "1.02284240605e-11"),
        (59, 7, "7.61574093899e-12"),
        (60, 4, "6.49330817037e-12"),
        (61, 4, "4.15088987460e-12"),
        (62, 3, "3.03936986611e-12"),
        (63, 2, "2.34183083200e-12"),
    ]:
        coupled = n <= 59
        add(n, Fraction(2**(2*n-76), det),
            "MW64 coupled norm-2 dual section" if coupled else "MW64 norm-2 dual section",
            f"{mw64}/DUAL_NORM2{'_COUPLED' if coupled else ''}.md", floor)
    add(64, 2**52, "MW64 jet-parity lattice", f"{mw64}/", "2.06730267406e-12")
    add(65, 2**53, "MW64 three-phase layers", f"{mw64}/LAYERS_65_66.md#65d",
        "9.05486589265e-13")
    add(66, Fraction(2**56, 7), "MW64 sheared six-layer packing",
        f"{mw64}/LAYERS_65_66.md#66d", "2.97543844771e-13")
    add(67, Fraction(229, 120)**67 / 100, "Gamma72 product-normal packing, 12 translates",
        "constructions/dim67/", "2.25740310941595e-13")

    pack = "research/mw64_rhombus66_20261205"
    rhombus = data(f"{pack}/results.json")
    assert rhombus["dimension"] == 66 and rhombus["status"] == "PASS"
    assert rhombus["minimum_squared"] == 16 and rhombus["motif_size"] == 16
    center_sq_lb = Fraction(rhombus["center_density_squared_lower"])
    # Exact center density is 2^30/(3 sqrt(3)+2 sqrt(7)).
    # Check the rational lower bound directly by isolating sqrt(21).
    gap = Fraction(2**60, center_sq_lb) - 55
    assert gap > 0 and gap**2 > 144*21
    assert center_sq_lb > max(r[0] for r in candidates[66])
    add(66, center_sq_lb, "MW64 rhombus-cluster packing", f"{pack}/README.md",
        rhombus["occupied_density_floor"])

    pack = "research/mw92_cyclic_93_96_20261128"
    mw92 = data(f"{pack}/results.json")
    assert mw92["minimum_squared"] == 16 and int(mw92["parent_covolume"]) == 47**7
    for row in mw92["rows"]:
        n = row["dimension"]
        assert n in (93, 94, 95, 96)
        floor = format(Decimal(row["occupiedDensityFloor"]).normalize(), "e")
        add(n, Fraction(4**n, 47**14 * int(row["verticalGramDeterminant"])),
            "Explicit MW92 cyclic-phase lattice", f"{pack}/README.md", floor)

    for pack, filename, label, expected in [
        ("mw64_parity_20261212", "sections", "MW64 parity section", {53, *range(55, 60)}),
        ("mw80_tilt_20261212", "results", "Displaced MW80 layers", {81, 82}),
        ("mw92_dual_20261212", "results", "Primitive MW92 section", {86, 87, 88, 89}),
    ]:
        path = f"research/{pack}"
        proof = data(f"{path}/{filename}.json")
        assert proof["status"] == "PASS"
        assert {x["dimension"] for x in proof["rows"]} == expected
        for row in proof["rows"]:
            n, t = row["dimension"], row.get("translates", 1)
            q = Fraction(row["center_density_squared"])
            m = Fraction(row["minimum_squared"])
            assert q == t*t*(m/4)**n/Fraction(row["gram_determinant"])
            if pack != "mw92_dual_20261212" or t > 1:
                assert q > max(x[0] for x in candidates[n])
            title = label if t == 1 else f"MW92 projection, {t} translates"
            add(n, q, title, f"{path}/README.md", row["occupied_density_floor"])

    path = "research/mw64_parity_20261212"
    grid = data(f"{path}/results.json")
    assert grid["status"] == "PASS" and grid["dimension"] == 66
    assert grid["minimum_squared"] == 16 and grid["motif_size"] == 9
    q = Fraction(grid["center_density_squared"])
    assert q == Fraction(9*2**66, 18*2**38)**2 > max(x[0] for x in candidates[66])
    add(66, q, "MW64 square grid, nine translates", f"{path}/README.md",
        grid["occupied_density_floor"])

    path = "research/bw64_layers_20261212"
    bw = data(f"{path}/results.json")
    assert bw["status"] == "PASS" and bw["cross_classes_checked"] == 338944
    assert [row["dimension"] for row in bw["rows"]] == [66, 67]
    for row, name in zip(bw["rows"], ["triangular grid", "FCC grid"]):
        n = row["dimension"]
        k = n - 64
        assert row["minimum_squared"] == 16 and row["translates"] == 3**k
        assert int(row["gram_determinant"]) == 2**76 * 9**k * (k+1)
        q = Fraction(row["center_density_squared"])
        assert q == Fraction(2**(2*n-76), k+1) > max(x[0] for x in candidates[n])
        add(n, q, f"Barnes–Wall {name}, {3**k} translates", f"{path}/README.md",
            row["occupied_density_floor"])

    sections = data(f"{path}/sections.json")
    assert sections["status"] == "PASS"
    assert [sec["dimension"] for sec in sections["rows"]] == [53, 54, 55]
    for sec in sections["rows"]:
        n = sec["dimension"]
        assert sec["minimum_squared"] == 16 and int(sec["gram_determinant"]) == 2**76
        q = Fraction(sec["center_density_squared"])
        assert q == 2**(2*n - 76) > max(x[0] for x in candidates[n])
        if n == 55:
            assert q > Fraction(5, 2)**55 / (2 * 3**24)
        add(n, q, "Barnes–Wall section", f"{path}/SECTIONS.md", sec["occupied_density_floor"])

    path = "research/mw92_triangles_20261225"
    tri = data(f"{path}/results.json")
    assert tri["dimension"] == 87 and tri["translates"] == 6
    assert tri["kind"] == "periodic nonlattice"
    m = Fraction(tri["minimum_squared"])
    det = int(tri["gram_determinant"])
    assert m == 16 - Fraction(tri["maximum_loss"]) == Fraction(640012, 41211)
    assert det == 47**9 * 79256170980
    q = Fraction(tri["center_density_squared"])
    assert q == 36 * (m/4)**87 / det > max(x[0] for x in candidates[87])
    add(87, q, "MW92 paired triangles, 6 translates", f"{path}/README.md",
        tri["occupied_density_floor"])

    assert set(candidates) == set(range(1, 97))
    return candidates


def build_table():
    candidates = build_candidates()
    pi_lower, _ = pi_interval()
    lines = [
        "# Sphere-packing lower bounds in dimensions 1–96", "",
        "[Cohn’s unrestricted table, 25 December 2026](research/cohn_listing_20261225/) · [Lattice catalog](LATTICE_LOWER_BOUNDS_1_48.md)", "",
        "These lower bounds measure the occupied fraction of space. Cohn lists exact",
        "optima in 1–4D, 8D and 24D. In 26D an [exact replay](research/kummer26_20261225/) bounds Kummer’s",
        "center density. The 49–96D entries use the November review",
        "and subsequent repository certificates. The 55D lattice exceeds",
        "the disputed Leterrier figure by 12.23%. Its proof gives the exact comparison.", "",
        "| Dimension | Occupied density at least | Construction or source |",
        "|---:|---:|---|",
    ]
    for n, choices in sorted(candidates.items()):
        center_squared, title, source, exact_floor = max(choices, key=lambda row: row[0])
        occupied_squared = center_squared * unit_ball_squared(n, pi_lower)
        if exact_floor is not None:
            assert Fraction(exact_floor)**2 <= occupied_squared
        density = (exact_floor or display_floor(occupied_squared)).lower()
        if n == 1:
            density = "1"
        if n == 11 and title == "Cohn’s alternating Witt slabs (2026)":
            lines.append(f"| 11 | {density} | [{title}]({source}), exact center density `577/16384`; adapts our [earlier phase-slip packing](research/witt11_phase_slip_20261127/PHASE_SLIP_11D.md) |")
        elif n == 14 and title == "Triangular Hamming–Witt stack":
            lines.append(f"| 14 | ≥{density} | [Triangular Hamming–Witt stack](constructions/dim14/) · [pinned comparator Λ14 — Leech (1964)](https://doi.org/10.4153/CJM-1964-065-1) |")
        elif n == 30 and title == "Cohn’s literature table":
            lines.append(f"| 30 | {density} | [Vardy’s T30 (1999)](https://doi.org/10.1090/S0002-9947-99-02169-8); matched by the [quaternary-code lattice](research/quaternary_29_30_20261122/) |")
        else:
            lines.append(f"| {n} | {density} | [{title}]({source}) |")

    lines.extend([
        "", "Rebuild the table with",
        "`python research/lower_bounds_1_96_20261122/verify_table.py --write`.",
        "Run the same command without `--write` to check the committed table.",
        "The inputs retain [Cohn’s centre-density factors](research/lower_bounds_1_96_20261122/cohn_inputs.json).",
        "The [previous literature review](research/covering_and_deep_cosets_20261115/PRIORITY.md)",
        "and [higher-dimensional comparison audit](research/range48_96_20261115/) document",
        "the scope of the underlying searches.", "",
    ])
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = ROOT / "LOWER_BOUNDS_1_96.md"
    table = build_table()
    if args.write:
        path.write_text(table)
    else:
        assert table == path.read_text()
    print("Verified density floors and sources for 96 dimensions.")
