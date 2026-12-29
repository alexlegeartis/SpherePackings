"""Recheck the three certificate families without the numerical optimizers."""

import argparse
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

from check_round import DELTA, DIMS

HERE = Path(__file__).resolve().parent


def run(*arguments):
    return subprocess.check_output([sys.executable, "-B", *arguments], cwd=HERE, text=True)


def check_one(row):
    n = int(row["n"])
    assert int(row["target_det"]) == DELTA[n]
    text = run("check.py", f"certificates/n{n}.json")
    assert text.splitlines()[-1] == f"PASS n={n} density < {row['upper']}"
    return text


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-j", type=int, default=2, help="parallel processes in the density check")
    args = parser.parse_args()
    with (HERE / "results.csv").open() as stream:
        table = list(csv.DictReader(stream))
    assert [int(r["n"]) for r in table] == DIMS
    with (HERE / "scope.csv").open() as stream:
        scope = list(csv.DictReader(stream))
    assert [int(r["n"]) for r in scope] == list(range(1, 49))
    assert [int(r["n"]) for r in scope if r["lattice_table_status_20261229"] == "exact"] == [
        *range(1, 13),
        16,
        24,
    ]
    targets = [Fraction(r["record_gram_determinant_qmin4"]) for r in scope]
    assert all(targets[n - 1] == d for n, d in DELTA.items())
    assert targets[23:29] == [1, 2, 3, 3, Fraction(9, 4), Fraction(3, 2)]
    assert all(0 < d <= 1 for d in targets[29:])
    with ThreadPoolExecutor(args.j) as pool:
        for report in pool.map(check_one, table):
            print(report, end="", flush=True)
    print(run("check_odd.py"), end="", flush=True)
    tests = run("check_round.py").splitlines()
    assert len(tests) == len(table)
    for row, line in zip(table, tests):
        assert line.startswith(f"PASS {row['n']}D ") and line.endswith(f" k={row['k']}")
        print(line)
    print("PASS 10 density, 15 odd determinant, 10 character and 10 projection certificates.")
