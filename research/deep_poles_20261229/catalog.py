"""Audit the proof inputs and generate the comparison with Cohn and the preceding release."""

import argparse
import csv
from contextlib import redirect_stdout
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from origin16_20261229 import catalog as before

PREVIOUS = before.HERE / "results.json"
INDEX = HERE / "results.json"
require = before.require
IMPROVED = {*range(9, 14), 15, 16, *range(19, 24), *range(25, 38), *range(40, 44)}
STAR_COMPARISONS = {19, 26, 31, 33, 34, 35, 36}


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def gain(row):
    return 100 * (1 - Q(row["upper"]) / Q(row["previous"]))


def audit(rows, html=None):
    old = read(PREVIOUS)
    with redirect_stdout(io.StringIO()):
        before.audit(old, html)
    require([r["n"] for r in rows] == [r["n"] for r in old], "dimension list")
    for r, prev in zip(rows, old):
        n = r["n"]
        for key in ("cohn", "reference"):
            require(r[key] == prev[key], f"{n}D table comparison")
        require(r["previous"] == prev["upper"], f"{n}D predecessor")
        if r["package"] != HERE.name:
            require(r["package"] == prev["package"] and not gain(r), f"{n}D inherited data")
            continue
        require(0 < Q(r["upper"]) < Q(r["previous"]) <= Q(r["cohn"]), f"{n}D improvement")
        if n == 16:
            folder = HERE / "d16"
            names = {"claim.json", "origin.json", "samples.npz", "nodes.json"}
            require(set(r["files"]) == names, "16D manifest")
            for name in names:
                require(digest(folder / name) == r["files"][name], name)
            proposal = read(folder / "origin.json")
            z = proposal["z"]
            norm = sum(z[::2]) - sum(z[1::2])
            require(norm > 0, "positive normalization")
            ratio = (sum(z) + Q(proposal["g"], 131070)) * 256 / (40320 * norm)
            require(ratio == Q(r["ratio"]) < Q(r["upper"]) < before.RATIO, "16D ratio")
            require(proposal["upper"] == r["upper"], "16D ceiling")
            continue
        path = HERE / "proofs" / f"d{n}.json"
        require(digest(path) == r["sha256"], str(path))
        proof = read(path)
        require(proof["n"] == n, "wrong dimension in proof")
        for star in proof["stars"]:
            gram = (HERE.parent / star["file"]).resolve()
            require(gram.is_relative_to(HERE.parent) and gram.suffix == ".json", "matrix path")
            require(digest(gram) == star["sha256"], str(gram))
        if "floor" in r:
            require(digest(HERE / f"nodes{n}.json") == r["nodes_sha256"], "dual data")
            require(Q(r["upper"]) < Q(r["floor"]) < Q(r["previous"]), "dual comparison")
    changed = [r for r in rows if r["package"] == HERE.name]
    require({r["n"] for r in changed} == IMPROVED, "wrong list of improvements")
    require({r["n"] for r in changed if "floor" in r} == STAR_COMPARISONS,
            "wrong list of star comparisons")
    print(f"PASS {len(rows)} unrestricted rows, {len(changed)} improvements over the preceding release")
    return changed


def render(rows):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["n", "cohn", "reference", "previous", "upper", "reduction_percent", "package"])
    lines = [
        "# Unrestricted sphere-packing upper bounds through 48D",
        "",
        "The table covers the open dimensions from 5 through 48. The two comparison columns use",
        "[Cohn’s table](https://cohn.mit.edu/sphere-packing/#data) as read on 29 December 2026",
        "and the [preceding project release](../origin16_20261229/results.json).",
        "The percentage measures the reduction from the preceding release. A blank entry marks an",
        "unchanged bound. The computer-assisted proofs have passed local checks and await independent review.",
        "",
        "[Machine-readable index](results.json) · [CSV](bounds.csv) · [Methods](METHODS.md) · [Verification](README.md#replay)",
        "",
        "| Dimension | Cohn | Previous | Upper bound | Reduction |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in rows:
        n, upper = row["n"], row["upper"]
        changed = row["package"] == HERE.name
        pct = f"{float(gain(row)):.7f}" if changed else ""
        writer.writerow([n, row["cohn"], row["reference"], row["previous"], upper, pct, row["package"]])
        link = "d16/origin.json" if n == 16 else f"proofs/d{n}.json" if changed else f"../{row['package']}/"
        # Keep comparable columns in fixed-point notation without rounding the endpoints.
        lines.append(f"| {n} | {row['cohn']} | {row['previous']} | [{Decimal(upper):f}]({link}) | {pct+'%' if pct else ''} |")
    return {"bounds.csv": out.getvalue(), "BOUNDS.md": "\n".join(lines)+"\n"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohn", type=Path, help="saved Cohn HTML from the comparison date")
    parser.add_argument("--write", action="store_true", help="regenerate Markdown and CSV")
    args = parser.parse_args()
    rows = read(INDEX)
    audit(rows, args.cohn)
    for name, content in render(rows).items():
        if args.write:
            (HERE / name).write_text(content)
        else:
            require((HERE / name).read_bytes() == content.encode(), name)
