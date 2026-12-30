"""Rebuild comparisons against the frozen December 30 registry snapshot."""
import argparse
import csv
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess

from replay import cases, HERE

BASE = "96dd3d2844668bfc600ca7cb8d98273dbeb5fb3e"
SCOPES = ["general", "lattice"]


def snapshot():
    def last(stem):
        raw = subprocess.check_output(
            ["git", "show", f"{BASE}:records/{stem}.csv"], cwd=HERE
        ).decode()
        rows = {int(r["dimension"]): r for r in csv.DictReader(raw.splitlines())}
        assert sorted(rows) == list(range(1, 97))
        return rows

    result = [{"n": n} for n in range(1, 97)]
    for scope in SCOPES:
        general = scope == "general"
        upper = last("upper" if general else "lattice-upper")
        lower = last("chronology" if general else "lattice-lower")
        for r in result:
            n = r["n"]
            r[scope+"_lower"] = lower[n]["occupied_lower"]
            r[scope+"_registered"] = upper[n]["occupied_upper"]
            r[scope+"_exact_upper"] = upper[n]["upper"]
            r[scope+"_status"] = "optimum" if n == 1 or upper[n]["kind"] == "optimum" else "open"
    return result


def compare(baseline, evidence):
    bounds = {(r["scope"], int(r["n"])): r for r in evidence}
    assert len(bounds) == len(evidence) and set(bounds) == set(cases())
    assert len(baseline) == 96
    results, overview = [], []
    for n, base in enumerate(baseline, 1):
        assert int(base["n"]) == n
        row = dict(n=n)
        for scope in SCOPES:
            lower = base[scope+"_lower"]
            registered = base[scope+"_registered"]
            previous = "1.75102693E-7" if (n, scope) == (50, "lattice") else registered
            status = base[scope+"_status"]
            new = bounds.get((scope, n))
            upper = new["upper"] if new else previous
            gain = (1-D(upper)/D(previous))*100
            assert 0 < D(lower) <= D(upper) <= D(previous) <= D(registered)
            if new:
                assert status == "open" and gain > 0
                assert Fraction(upper) < Fraction(base[scope+"_exact_upper"])
                file = cases()[(scope, n)]
                assert new["witness"] == file
                assert sha256((HERE/file).read_bytes()).hexdigest() == new["sha256"]
                results.append(dict(
                    scope=scope, n=n, lower=lower, registered=registered, previous=previous,
                    upper=upper, decrease_percent=f"{gain:.10g}", method=new["method"],
                    witness=file, sha256=new["sha256"], cells=new["cells"]
                ))
            row[scope+"_lower"] = lower
            row[scope+"_previous"] = previous
            row[scope+"_upper"] = upper
            row[scope+"_decrease_percent"] = f"{gain:.10g}" if new else "0"
            row[scope+"_upper_over_lower"] = f"{D(upper)/D(lower):.11g}"
            row[scope+"_status"] = "research" if new else status
        assert D(row["lattice_upper"]) <= D(row["general_upper"])
        overview.append(row)
    return sorted(results, key=lambda x: (x["scope"], x["n"])), overview


def csv_bytes(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", type=Path)
    parser.add_argument("--check-git", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    base = HERE / "baseline.csv"
    if args.check_git:
        initial = csv_bytes(snapshot())
        if args.write:
            base.write_bytes(initial)
        assert base.read_bytes() == initial
    with base.open() as f:
        baseline = list(csv.DictReader(f))
    path = HERE / "results.csv"
    if args.receipts:
        evidence = [json.loads(p.read_bytes()) for p in args.receipts.glob("*.json")]
    else:
        assert not args.write
        with path.open() as f:
            evidence = list(csv.DictReader(f))
    proofs, overview = compare(baseline, evidence)
    for dest, rows in [(path, proofs), (HERE/"bounds-1-96.csv", overview)]:
        actual = csv_bytes(rows)
        if args.write:
            dest.write_bytes(actual)
        assert dest.read_bytes() == actual
    print("PASS", len(proofs), "strict improvements across", len(overview), "dimensions checked")


if __name__ == "__main__":
    main()
