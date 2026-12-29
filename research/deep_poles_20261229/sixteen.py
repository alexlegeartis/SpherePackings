"""Reproduce the local proof and the joint replacement in dimension 16."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "d16"
PREVIOUS = HERE.parent / "origin16_20261229"
sys.path.insert(0, str(PREVIOUS))
import check
import replay
import control
from flint import ctx

PRIOR = Fraction(1543183633811422683262969223, 68808478261977625539608815050)


def inputs():
    row, = (r for r in json.loads((HERE / "results.json").read_bytes()) if r["n"] == 16)
    check.require(set(row["files"]) == {"claim.json", "origin.json", "samples.npz", "nodes.json"}, "16D manifest")
    for name, digest in row["files"].items():
        check.require(sha256((DATA / name).read_bytes()).hexdigest() == digest, name)
    doc = json.loads((DATA / "claim.json").read_bytes())
    proof = json.loads((DATA / "origin.json").read_bytes())
    check.require(row["upper"] == proof["upper"] and Fraction(row["upper"]) < PRIOR, "comparison")
    return row, doc, proof


def run(method, sp2=None, jobs=4):
    row, doc, proof = inputs()
    previous = check.read(PREVIOUS / "claim.json", check.CLAIM)
    with ctx.workprec(896):
        floor = control.control(previous, path=DATA / "nodes.json", degree=195,
                                floor=check.Q(2242722, 10**8), label="Previous 16D")
    check.require(Fraction(row["upper"]) < Fraction(str(floor)), "dual comparison")
    if method == "quick":
        result = check.run(doc, proof)
    else:
        check.require(sp2 is not None, "pass --sp2 with the upstream checkout")
        result = replay.replay(sp2, method, jobs, package=DATA, digest=row["files"]["claim.json"])
    check.require(Fraction(str(result)) == Fraction(row["ratio"]), "16D exact ratio")
    print("16D exact comparison with the preceding certificate passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path)
    parser.add_argument("--method", choices=("quick", "preflight", "interval", "integer", "both"),
                        default="both")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    run(args.method, args.sp2, args.jobs)
