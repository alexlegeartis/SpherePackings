"""Check the combined table, source comparisons and certificate digests."""

import argparse
import csv
import json
import sys
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from variable_poles_20261228 import catalog as previous


def read_index():
    return json.loads((HERE / "results.json").read_bytes())


def audit(rows, cohn=None, sp2=None):
    prior = previous.read("results.json")
    previous.match_sources(prior, cohn, sp2)
    previous.render(prior)
    assert [r["n"] for r in rows] == [r["n"] for r in prior]
    used = set()
    changed = set()
    for r, old in zip(rows, prior):
        n = r["n"]
        assert type(n) is int
        assert r["baseline"] == old["upper"]
        check = {k: v for k, v in r.items() if k not in ("baseline", "package")}
        if r["package"] == previous.HERE.name:
            assert check == old
            continue
        assert n >= 9 and r["package"] == HERE.name
        assert 0 < Fraction(r["upper"]) < Fraction(r["baseline"])
        assert set(check) == set(old)
        assert all(
            check[k] == v
            for k, v in old.items()
            if k not in ("upper", "sha256", "center_upper")
        )
        path = HERE / "proofs" / f"d{n}.json"
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == r["sha256"]
        changed.add(path)
        proof = json.loads(raw)
        assert proof["n"] == n and type(proof["n"]) is int
        wide = False
        for star in proof["stars"]:
            gram = (HERE.parent / star["file"]).resolve()
            assert gram.is_relative_to(HERE.parent)
            assert sha256(gram.read_bytes()).hexdigest() == star["sha256"]
            if gram.parent == HERE / "gram":
                used.add(gram)
                h = json.loads(gram.read_bytes())
                assert h["dim"] == n
                assert float.fromhex(h["s0_hex"]) > 0.58 and star["power"] > 0
                wide = True
        assert wide
    assert used == set((HERE / "gram").glob("*.json"))
    assert changed == set((HERE / "proofs").glob("*.json"))


def render(rows):
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        [
            "n",
            "strict_upper",
            "baseline_b76d405",
            "urban",
            "previous_project",
            "cohn_display",
            "cohn_reference",
            "percent_below_baseline",
            "percent_below_urban",
            "percent_below_best_source",
            "package",
        ]
    )
    table = []
    gains = []
    changes = []
    for row in rows:
        n = row["n"]
        v, base, u, p = [
            Fraction(row[k]) for k in ("upper", "baseline", "urban", "previous")
        ]
        rel, urban, best = [100 * (1 - v / x) for x in (base, u, min(u, p))]
        assert rel >= 0 and best > 0
        if rel > 0:
            changes.append(rel)
        gains.append(best)
        a, b, c = map(previous.percent, (rel, urban, best))
        writer.writerow(
            [
                n,
                row["upper"],
                row["baseline"],
                row["urban"],
                row["previous"],
                row["cohn"],
                row["reference"],
                a,
                b,
                c,
                row["package"],
            ]
        )
        src = "Urban" if u < p else "Project"
        before = row["urban" if u < p else "previous"]
        note = f"{a}%" if rel else "unchanged"
        href = (
            f"proofs/d{n}.json"
            if rel
            else f"../{row['package']}/proofs/d{n}.json"
            if n >= 9
            else f"../{row['package']}/EXTERIOR.md"
        )
        table.append(
            f"| {n} | {src} | {before} | {row['baseline']} | [{row['upper']}]({href}) | {note} | {c}% |"
        )
    md = f"""# Strict upper bounds for unrestricted packing density through 48D

[Proof](PROOF.md) · [Verification](README.md#replay) · [CSV](bounds.csv) · [JSON](results.json)

The new calculations lower **{len(changes)}** bounds from [b76d405](../variable_poles_20261228/BOUNDS.md).
Of these, **{sum(x >= 1 for x in changes)}** drop by at least 1% and **{sum(x >= 2 for x in changes)}** by at least 2%.
The other rows retain their earlier proofs. Each endpoint links to its certificate or proof.

On 28 December 2026 [Cohn's table](https://cohn.mit.edu/sphere-packing/) credited
[Urban](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/results.csv) in 31 rows and this project in 11.
The source is the smaller of Urban's endpoint and the project's pre-28 December
endpoint, before rounding for display. The CSV includes both inputs and the
separate decrease from Urban. The median decrease across all 42 rows from the
better source is **{previous.percent(median(gains))}%**.

Smaller upper bounds on occupied volume fraction are stronger. The last two
columns show relative decreases rounded down to six decimal places.
The exact densities in 8D and 24D are excluded. The new proofs await
independent review.

| Dimension | Source | Source upper | b76d405 | Current strict upper | From b76d405 | From source |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
"""
    return {"bounds.csv": out.getvalue(), "BOUNDS.md": md + "\n".join(table) + "\n"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohn", type=Path)
    parser.add_argument("--sp2", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = read_index()
    audit(rows, args.cohn, args.sp2)
    for name, value in render(rows).items():
        if args.write:
            (HERE / name).write_text(value)
        else:
            assert (HERE / name).read_text() == value, name
    print(
        f"PASS 42 comparisons, {sum(r['package'] == HERE.name for r in rows)} new upper bounds."
    )


if __name__ == "__main__":
    main()
