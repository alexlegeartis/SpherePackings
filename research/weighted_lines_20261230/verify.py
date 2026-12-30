"""Replay the second set of December 30 upper bounds without a numerical optimizer."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "natural_upper_20261230"
sys.path.insert(0, str(PREVIOUS))
import replay
import harmonic

if not __debug__:
    raise RuntimeError("Enable assertions to verify the certificates.")


def read(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def cases():
    ids = {}
    for folder in ("general", "lattice", "joint"):
        scope = "general" if folder == "general" else "lattice"
        for path in sorted((HERE / folder).glob("n*.json")):
            key = scope, int(path.stem[1:])
            assert key not in ids and 1 <= key[1] <= 96
            ids[key] = str(path.relative_to(HERE))
    return ids


def verify(job):
    (scope, n), witness = job
    path = HERE / witness
    raw = path.read_bytes()
    record = json.loads(raw)
    if path.parent.name == "joint":
        assert scope == "lattice"
        value, cells = replay.joint_bound(n, path, record, radial_degree=20 if n >= 26 else 14)
        method = "joint classes"
    else:
        value, cells = harmonic.check(n, record, scope == "lattice")
        method = "harmonics"
    assert path.read_bytes() == raw
    return dict(scope=scope, n=n, upper=replay.ceiling(value), method=method,
                witness=witness, sha256=sha256(raw).hexdigest(),
                cells="/".join(map(str, cells)))


def csv_bytes(rows):
    buf = io.StringIO()
    out = csv.DictWriter(buf, fieldnames=rows[0].keys(), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    return buf.getvalue().encode()


def tables(evidence, write=False):
    selected = {(r["scope"], int(r["n"])): r for r in evidence}
    ids = cases()
    assert len(evidence) == len(selected) and set(selected) == set(ids)
    old = read(PREVIOUS / "bounds-1-96.csv")
    registered = read(PREVIOUS / "baseline.csv")
    assert len(old) == len(registered) == 96
    results, overview = [], []
    for n, (a, b) in enumerate(zip(old, registered), 1):
        assert int(a["n"]) == int(b["n"]) == n
        row = dict(n=n)
        for scope in ("general", "lattice"):
            key = scope, n
            prefix = scope + "_"
            lower = a[prefix+"lower"]
            original = a[prefix+"previous"]
            prior = a[prefix+"upper"]
            status = a[prefix+"status"]
            item = selected.get(key)
            upper = item["upper"] if item else prior
            gain = (1-Decimal(upper)/Decimal(prior))*100
            assert 0 < Decimal(lower) <= Decimal(upper) <= Decimal(prior) <= Decimal(original)
            cumulative = (1-Decimal(upper)/Decimal(original))*100
            if item:
                assert status != "optimum" and gain > 0
                assert Fraction(upper) < Fraction(b[prefix+"exact_upper"])
                assert item["witness"] == ids[key]
                assert item["sha256"] == sha256((HERE / ids[key]).read_bytes()).hexdigest()
                results.append(dict(scope=scope, n=n, lower=lower, previous=prior,
                                    upper=upper, decrease_percent=f"{gain:.10g}",
                                    method=item["method"], witness=ids[key],
                                    sha256=item["sha256"], cells=item["cells"]))
            row[prefix+"lower"] = lower
            row[prefix+"before_both"] = original
            row[prefix+"previous"] = prior
            row[prefix+"upper"] = upper
            row[prefix+"decrease_percent"] = f"{gain:.10g}" if item else "0"
            row[prefix+"cumulative_decrease_percent"] = f"{cumulative:.10g}" if cumulative else "0"
            row[prefix+"upper_over_lower"] = f"{Decimal(upper)/Decimal(lower):.11g}"
            row[prefix+"status"] = "improved" if item else status
        assert Decimal(row["lattice_upper"]) <= Decimal(row["general_upper"])
        overview.append(row)
    results.sort(key=lambda r: (r["scope"], r["n"]))
    for name, rows in [("results.csv", results), ("bounds-1-96.csv", overview)]:
        path = HERE / name
        actual = csv_bytes(rows)
        if write:
            path.write_bytes(actual)
        assert path.read_bytes() == actual, name
    print("PASS", len(results), "improvements, 96 comparison rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", choices=("general", "lattice"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--tables-only", action="store_true", help="Check hashes and comparisons only")
    parser.add_argument("dimensions", type=int, nargs="*")
    args = parser.parse_args()
    evidence = read(HERE / "results.csv")
    tables(evidence)
    if args.tables_only:
        return
    ids = cases()
    expected = {(r["scope"], int(r["n"])): r for r in evidence}
    selected = [k for k in sorted(ids) if (args.scope is None or k[0] == args.scope)
                and (not args.dimensions or k[1] in args.dimensions)]
    if not selected or set(args.dimensions) - {n for _, n in selected}:
        parser.error("Choose dimensions with certificates for the selected scope.")
    with ProcessPoolExecutor(args.jobs) as pool:
        for row in pool.map(verify, [(k, ids[k]) for k in selected]):
            key = row["scope"], row["n"]
            assert all(expected[key][k] == str(v) for k, v in row.items())
            print("PASS", *key, "<", row["upper"], row["method"], row["cells"], flush=True)
    print("PASS", len(selected), "certificates")


if __name__ == "__main__":
    main()
