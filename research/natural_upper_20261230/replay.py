"""Verify every result independently of the numerical optimizer."""
import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx, fmpq as Q

import compact
import inputs
import planes
from schur import tighten

HERE = Path(__file__).resolve().parent
JOINT = HERE.parent / "cyclic_lattice_20261229/joint_classes"
sys.path.insert(0, str(JOINT))
import verify_joint as joint

if not __debug__:
    raise RuntimeError("Enable assertions for the proofs.")


def joint_bound(n, path, data, *, radial_degree=14):
    r = joint.Joint(path)
    assert r.n == n and tighten(json.loads(path.read_bytes())) == data
    counts = (*r.scalar(), joint.long_test(r), joint.triangle_test(r, radial_degree=radial_degree))
    ctx.prec = 256
    cost = sum(r.z) + r.pad + Q(r.B[0][0][0], 2) + Q(r.A[0][0][0], 2*(2**n-1))
    assert cost > 0 and r.unit > 0
    a = arb(n)/2
    val = arb(cost/r.unit)*(arb(r.S)/8)**a/(a+1).gamma()
    assert val < arb(compact.base.rational(r.out))
    return val, counts


def ceiling(x):
    """18 significant digits. Only the choice of scale uses a floating estimate."""
    assert x > 0
    e = 17 - Decimal(str(float(x))).adjusted()
    k = int((x * 10**e).upper().ceil().unique_fmpz())
    upper = str(Decimal(k).scaleb(-e))
    assert x < arb(compact.base.rational(upper))
    return upper


def cases():
    ids = {("general", i): "inputs.py" for i in (5, 6, 7)}
    for directory in ("general", "lattice", "joint"):
        scope = "general" if directory == "general" else "lattice"
        for path in sorted((HERE / directory).glob("n*.json")):
            key = scope, int(path.stem[1:])
            assert key not in ids and 1 <= key[1] <= 96
            ids[key] = str(path.relative_to(HERE))
    return ids


def verify(job):
    (scope, n), witness, sp2, r9 = job
    path = HERE / witness
    raw = path.read_bytes()
    if witness == "inputs.py":
        assert sp2 is not None
        value, counts = inputs.low(n, sp2)
        method = "exterior"
    else:
        data = json.loads(raw)
        if "plane" in data:
            assert scope == "lattice" and r9 is not None
            value, counts = planes.check(n, data, r9)
            method = "plane with classes" if data["prices"] else "plane"
        elif path.parent.name == "joint":
            value, counts = joint_bound(n, path, data)
            method = "joint classes"
        else:
            lattice = scope == "lattice"
            value, counts = compact.check(n, data, lattice)
            method = ("lines" if lattice else "three powers" if n == 51 else
                      "two shells" if "split" in data["kernel"] else "compact")
    assert raw == path.read_bytes()
    return dict(scope=scope, n=n, upper=ceiling(value), method=method, witness=witness,
                sha256=sha256(raw).hexdigest(), cells="/".join(map(str, counts)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", choices=("general", "lattice"))
    parser.add_argument("--sp2", type=Path, help="Pinned sp2 checkout for general 5D–7D")
    parser.add_argument("--r9", type=Path, help="Pinned Zubrilina proof archive for the plane signs")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--receipts", type=Path, help="Also write a receipt per proof")
    parser.add_argument("dimensions", type=int, nargs="*")
    args = parser.parse_args()
    ids = cases()
    selected = [k for k in sorted(ids) if (args.scope is None or k[0] == args.scope)
                and (not args.dimensions or k[1] in args.dimensions)]
    if not selected or set(args.dimensions) - {n for _, n in selected}:
        parser.error("Select dimensions with a new certificate in the requested scope.")
    if any(ids[k] == "inputs.py" for k in selected) and args.sp2 is None:
        parser.error("General 5D–7D require --sp2. See README.md.")
    if args.r9 is None and any(scope == "lattice" and 37 <= n <= 48 and n not in (45, 46)
                               for scope, n in selected):
        parser.error("The plane proofs require --r9. See README.md.")
    if args.receipts:
        args.receipts.mkdir(parents=True, exist_ok=True)
    table = HERE / "results.csv"
    if table.exists():
        with table.open() as f:
            expected = {(r["scope"], int(r["n"])): r for r in csv.DictReader(f)}
        assert set(expected) == set(ids)
    else:
        assert args.receipts is not None
    with ProcessPoolExecutor(args.jobs) as pool:
        pending = [pool.submit(verify, (k, ids[k], args.sp2, args.r9)) for k in selected]
        for task in pending:
            row = task.result()
            key = row["scope"], row["n"]
            if table.exists():
                assert all(expected[key][k] == str(v) for k, v in row.items())
            if args.receipts:
                dest = args.receipts / f"{key[0]}-{key[1]}.json"
                dest.write_text(json.dumps(row) + "\n")
            print("PASS", *key, "<", row["upper"], row["method"], row["cells"], flush=True)
    print("PASS", len(selected), "certificates")


if __name__ == "__main__":
    main()
