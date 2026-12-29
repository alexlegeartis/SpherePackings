"""Audit the 29 December 2026 unrestricted upper bounds and their comparisons."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "wide_stars_20261228" / "results.json"
URBAN = Q(1543379222455306696868543764, 68813760717989879482273658625)
RATIO = Q(1543183633811422683262969223, 68808478261977625539608815050)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    part = path.read_text().split('id="data"', 1)[1].split("</table>", 1)[0]
    rows = {}
    for tr in re.findall(r"<tr>(.*?)</tr>", part, re.S):
        cells = re.findall(r"<td>(.*?)</td>", tr, re.S)
        if len(cells) == 7:
            ref = re.findall('href="#([0-9]+)"', cells[-1])[-1]
            rows[int(cells[0])] = (cells[4], int(ref))
    return rows


def audit(rows, html=None):
    prior = json.loads(PREVIOUS.read_bytes())
    dims = [n for n in range(5, 49) if n not in (8, 24)]
    require([r["n"] for r in rows] == [r["n"] for r in prior] == dims, "dimensions")
    if html:
        listed = {r["n"]: (r["cohn"], r["reference"]) for r in rows}
        require(table(html) == listed, "Cohn snapshot mismatch")

    for r, old in zip(rows, prior):
        n = r["n"]
        upper, cohn = Q(r["upper"]), Q(r["cohn"])
        if n != 16:
            require(r["package"] == old["package"] and r["upper"] == old["upper"],
                    f"changed inherited bound in {n}D")
            require(r["reference"] == 27 and 0 <= cohn-upper < Q(1, 10**16),
                    f"unexpected table comparison in {n}D")
            continue
        require(r["reference"] == 38 and r["cohn"] == "0.0224283516313014", "16D comparator")
        require(r["package"] == HERE.name and r["previous"] == old["upper"], "16D provenance")
        files = {"claim.json", "origin.json", "nodes.json", "sources.json", "samples.npz"}
        require(set(r["files"]) == files, "incomplete 16D input manifest")
        for name, digest in r["files"].items():
            require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
        proposal = json.loads((HERE / "origin.json").read_bytes())
        z = proposal["z"]
        q = sum(z[::2]) - sum(z[1::2])
        ratio = (sum(z) + Q(proposal["g"], 131070)) * 256 / (40320*q)
        require(q > 0 and RATIO == ratio == Q(r["ratio"]), "16D exact quotient")
        require(proposal["upper"] == r["upper"] and ratio < upper < URBAN < cohn, "16D ceiling")
        require((upper-ratio) < Q(1, 10**16), "16D rounding")
        require(100*(1-upper/URBAN) > Q("0.00499668"), "Urban comparison")
        require(100*(1-upper/Q(old["upper"])) > Q("2.464915"), "project comparison")
    print("PASS 42 unrestricted rows, 41 inherited bounds, 16D <", proposal["upper"])
    print("16D reduction exceeds 0.00499668% from Urban and 2.464915% from 28 December")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohn", type=Path, help="optional saved Cohn page of 29 December")
    audit(json.loads((HERE / "results.json").read_bytes()), parser.parse_args().cohn)
