"""Replay the two upper histories. A universal bound applies in both classes."""

import csv
from dataclasses import dataclass
import json

import lattice
from classical import levenshtein96, root_up, simplex, volume
from history import (DIMS, END, REPO, ROOT, Q, V2, data, git, rows, timestamps)

SNAPSHOT = "../research/cohn_listing_20261225/snapshot.json"
JOINT = "research/cyclic_lattice_20261229/joint_classes/results.csv"
CATALOG = "LATTICE_UPPER_BOUNDS_9_48.json"
ALL = "general"
LAT = "lattice"
DEC30 = ("natural_upper_20261230", "weighted_lines_20261230",
         "edge_triangles_20261230", "common_neighbors_20261230")


@dataclass(frozen=True)
class Bound:
    d: int
    when: str
    scope: str
    q: Q  # occupied fraction (not squared)
    kind: str
    credit: str
    method: str
    source: str


def classical():
    for d in range(3, 97):
        yield Bound(d, "1919" if d == 3 else "1929", ALL, root_up(Q((d+2)**2, 2**(d+2))),
                    "formula", "H. F. Blichfeldt", "Gauge function", "METHODS.md#classical-bounds")
        yield Bound(d, "1958", ALL, simplex()[d], "formula", "C. A. Rogers", "Simplex bound",
                    "../research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md")
    # Cohn & Elkies, Table 3. Last column is center density in 4–36D.
    centers = "0.13126 0.09975 0.08084 0.06933 0.06251 0.05900 0.05804 0.05932 0.06279 0.06870 0.07750 0.08999 0.10738 0.13150 0.16503 0.21202 0.27855 0.37389 0.51231 0.71601 1.01998 1.48001 2.18614 3.28537 5.02059 7.79782 12.30390 19.71397 32.06222 52.90924 88.55925 150.29783 258.54994".split()
    assert len(centers) == 33
    for d, c in enumerate(centers, 4):
        yield Bound(d, "2003", ALL, volume(d, Q(c)**2), "table", "Cohn & Elkies",
                    "Linear programming", "https://arxiv.org/pdf/math/0110009#page=23")
    yield Bound(96, "1979", ALL, levenshtein96(), "formula", "V. I. Levenshtein",
                "Bessel bound", "https://arxiv.org/pdf/math/0110009#page=12")


def optima():
    cat = json.loads((ROOT / CATALOG).read_text())["dimensions"]
    low, _ = lattice.bounds()
    refs = data("cohn_listing_20261225/snapshot.json")["references"]
    for d, date, author, ref in [
        (2, "1773", "J.-L. Lagrange", 31), (3, "1831", "C. F. Gauss", 19),
        (4, "1872", "Korkine & Zolotareff", 26), (5, "1877", "Korkine & Zolotareff", 28),
        (6, "1935", "H. F. Blichfeldt", 6), (7, "1935", "H. F. Blichfeldt", 6),
        (8, "1944", "L. J. Mordell", 36), (9, "2025-08-28", "Dutour Sikirić & van Woerden", 17),
        *((d, "2026-11-22", "Géraud-Stewart & Naccache", 20) for d in range(10, 13)),
        (16, "2026-12-29", "Josef Urban", None),
        (24, "2004", "Cohn & Kumar", 10),
    ]:
        src = cat[7]["proof"] if not ref else (refs[str(ref)]["links"] or [SNAPSHOT])[0]
        if d == 24:
            src = "https://arxiv.org/abs/math/0403263"
        yield Bound(d, date, LAT, volume(d, low[d]), "optimum", author, "Lattice optimum", src)
        # Mordell's inequality in center density, using the newly available rank.
        if d in (8, 9, 12):
            n = d+1
            q = volume(n, root_up((4*low[d])**n, n-2))
            if n == 13:
                # Much finer enclosure is essential for the Farey improvement.
                q = Q(cat[n-9]["benchmark_upper_rational"])
            yield Bound(n, date, LAT, q, "derived", "Mordell + rank "+str(d),
                        "Dimension recurrence", "METHODS.md#classical-bounds")
    for d, date, author, src in [
        (2, "1910", "Axel Thue", "METHODS.md#exact-values"),
        (3, "1998", "Hales & Ferguson", "https://annals.math.princeton.edu/2005/162-3/p01"),
        (4, "2026-12-25", "Kevin Li / M. Jaswal", "METHODS.md#exact-values"),
        (8, "2016", "Maryna Viazovska", "https://arxiv.org/abs/1603.04246"),
        (24, "2016", "Cohn, Kumar, Miller, Radchenko & Viazovska", "https://arxiv.org/abs/1603.06518"),
    ]:
        yield Bound(d, date, ALL, volume(d, low[d]), "optimum", author, "Unrestricted optimum", src)


def reports():
    sources = {}
    for r in rows("upper-reports.csv"):
        src = r["source"]
        if r["kind"] == "project":
            if src not in sources:
                sources[src] = git("show", src).replace("−", "-")
            assert r["upper"].lstrip("0") in sources[src], r
            sha, path = src.split(":")
            assert timestamps()[sha] == r["date"]
            src = f"{REPO}/blob/{sha}/{path}"
        else:
            assert src.startswith("https://") or src == SNAPSHOT
        yield Bound(int(r["dimension"]), r["date"], r["scope"], Q(r["upper"]),
                    r["kind"], r["credit"], r["method"], src)


def chronological(e):
    # The 26 December comparison already uses the 00:07 weighted-stars release.
    # Nowicki's manuscript explicitly compares with the December 30 exterior bound.
    after_release = e.when == "2026-12-26" or (
        e.when == "2026-12-30" and e.source == "https://zenodo.org/records/25804237"
    )
    return e.when + ("Z" if after_release else "")


def replay():
    start = {d: [Bound(d, "", ALL, Q(1), "start", "", "Volume ceiling",
                       "METHODS.md#classical-bounds")] for d in DIMS}
    general, restricted = start, {d: list(v) for d, v in start.items()}
    # Preserve the input order for successive packages with one witness date.
    for e in sorted([*classical(), *optima(), *reports()], key=chronological):
        assert e.scope in (LAT, ALL) and 0 < e.q <= 1 and e.when[:10] <= END
        for archive in ([general, restricted] if e.scope == ALL else [restricted]):
            chain = archive[e.d]
            if e.q < chain[-1].q:
                assert chain[-1].kind != "optimum", (e, chain[-1])
                chain.append(e)
    return general, restricted


def december_study(e):
    return next((name for name in DEC30 if e.source.endswith(f"/research/{name}/results.csv")), None)


def verify_december_tables(general, restricted):
    """Compare each selected step with the published tables, including unchanged rows."""
    base = rows("../research/natural_upper_20261230/baseline.csv")
    tables = [rows(f"../research/{name}/bounds-1-96.csv") for name in DEC30]
    for table in [base, *tables]:
        assert [int(r["n"]) for r in table] == list(DIMS)
    for scope, archive in [(ALL, general), (LAT, restricted)]:
        for d, steps in archive.items():
            previous = next(e for e in reversed(steps) if e.when < "2026-12-30")
            assert previous.q == Q(base[d-1][scope+"_exact_upper"]), (scope, d)
            # Retain exact optima and rational bounds behind rounded displays.
            displayed = Q(base[d-1][scope+"_registered"])
            selected = []
            for name, table in zip(DEC30, tables, strict=True):
                q = Q(table[d-1][scope+"_upper"])
                if q != displayed:
                    assert q < displayed and q < previous.q, (scope, d, name)
                    selected.append((scope, q, name))
                    displayed = q
            actual = [(e.scope, e.q, december_study(e)) for e in steps
                      if e.when.startswith("2026-12-30") and e.kind == "project"]
            assert actual == selected, (scope, d, actual, selected)
    for r in data("deep_poles_20261229/results.json"):
        assert Q(base[r["n"]-1]["general_exact_upper"]) == Q(r["upper"]), r["n"]
    with (ROOT / JOINT).open() as f:
        for r in csv.DictReader(f):
            assert Q(base[int(r["n"])-1]["lattice_exact_upper"]) == Q(r["upper"]), r["n"]


def verify(general, restricted, lower, lattice_lower):
    verify_december_tables(general, restricted)
    for d in DIMS:
        assert restricted[d][-1].q <= general[d][-1].q
        for upper, bottom in [(general, lower), (restricted, lattice_lower)]:
            assert upper[d][-1].q**2 >= V2[d]*bottom[d][-1].q, d
    for r in data("two_shells_20261225/results.json"):
        d = r["dimension"]
        assert general[d][-1].q <= Q(r["density_upper"]), d
    for r in json.loads((ROOT / CATALOG).read_text())["dimensions"]:
        d = r["dimension"]
        assert restricted[d][-1].q <= Q(r["proof_upper_rational"]), d
