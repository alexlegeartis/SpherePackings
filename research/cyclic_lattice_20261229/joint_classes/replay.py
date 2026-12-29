"""Recheck the density table and two controls in separate processes."""

import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
HERE = Path(__file__).resolve().parent


def run(item):
    name, n, ans = item
    report = subprocess.check_output(
        [sys.executable, "-B", "verify_joint.py", f"certificates/{name}.json"], cwd=HERE, text=True
    )
    assert report.splitlines()[-1] == f"PASS {n}D density < {ans}"
    return report


def check():
    with (HERE / "results.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (HERE.parent / "results.csv").open() as f:
        old = list(csv.DictReader(f))
    assert [int(r["n"]) for r in rows] == [13, 14, 15, 17, 18, 19, 20, 21, 22, 23]
    tests = []
    for a, b in zip(rows, old, strict=True):
        assert a["n"] == b["n"] and a["prior_upper"] == b["upper"]
        assert a["record_density_prefix"] == b["record_density_prefix"]
        assert Fraction(b["record_density_prefix"]) < Fraction(a["upper"]) < Fraction(b["upper"])
        tests.append(("n" + a["n"], a["n"], a["upper"]))
    tests += [
        ("occupied23", "23", "0.00223793288454741"),
        ("radial23", "23", "0.00225518825401636"),
    ]
    assert sorted(x[0] for x in tests) == sorted(
        p.stem for p in (HERE / "certificates").glob("*.json")
    )
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "4"))) as pool:
        for report in pool.map(run, tests):
            print(report, end="", flush=True)
    print("PASS ten strict improvements and two controls")


if __name__ == "__main__":
    check()
