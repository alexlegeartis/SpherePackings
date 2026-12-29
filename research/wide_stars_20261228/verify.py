"""Verify the through-48D table and the limits of refitting older stars."""

import argparse
import json
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

from flint import arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from variable_poles_20261228 import verify as old
from wide_stars_20261228 import catalog, control


def load(package, n, expected):
    raw = (package / "proofs" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == expected
    w = json.loads(raw)
    assert w["n"] == n and type(w["n"]) is int
    return w


def replay(task):
    row, exe, _sp2 = task
    n = row["n"]
    if row["package"] == old.HERE.name:
        return old.replay(task) + " (b76d405)"
    assert row["package"] == HERE.name
    upper = old.compare(row)
    baseline = old.base.rational(row["baseline"])
    assert upper < baseline
    w = load(HERE, n, row["sha256"])
    den, center, a, b, c = old.evaluate(w, exe)
    assert 0 < den < arb(upper)
    assert 0 < center < arb(old.base.rational(row["center_upper"]))
    message = f"PASS {n}D  density < {row['upper']}  angular={a}, star tests={b}, radial={c}, center < {row['center_upper']}"
    if n in control.DIMS:
        original = next(r for r in catalog.previous.read("results.json") if r["n"] == n)
        before = load(old.HERE, n, original["sha256"])
        assert w["s0"] == before["s0"]
        assert len(w["laguerre"]) <= len(before["laguerre"])
        floor = control.check(n, before)
        lower = old.base.rational(control.FLOORS[n])
        assert arb(lower) < floor < arb(baseline)
        assert lower > baseline * old.Q(9996, 10000)
        assert 100 * (1 - upper / lower) > old.base.rational(control.GAINS[n])
        message += f", refit floor > {control.FLOORS[n]} (degree {len(before['laguerre']) - 1})"
    return message


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", type=int, nargs="*")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--new", action="store_true", help="only the new wide-star proofs"
    )
    parser.add_argument(
        "--sp2", type=Path, help="include 5D through 7D with a local sp2 checkout"
    )
    args = parser.parse_args()
    rows = catalog.read_index()
    catalog.audit(rows)
    chosen = [
        r
        for r in rows
        if (args.sp2 or r["n"] >= 9)
        and (not args.new or r["package"] == HERE.name)
        and (not args.dims or r["n"] in args.dims)
    ]
    if (
        not chosen
        or args.jobs < 1
        or args.dims
        and set(args.dims) != {r["n"] for r in chosen}
    ):
        parser.error(
            "Choose supported dimensions and a positive job count. 5–7 require --sp2."
        )
    if any(r["n"] < 9 for r in chosen):
        print(
            "5–7D use the external crop inequalities documented in variable_poles_20261228/EXTERIOR.md.",
            flush=True,
        )
    with tempfile.TemporaryDirectory() as work:
        exe = old.previous.checker(work) if any(r["n"] >= 9 for r in chosen) else None
        tasks = [(r, exe, args.sp2) for r in chosen]
        with ProcessPoolExecutor(max_workers=min(len(tasks), args.jobs)) as pool:
            for msg in pool.map(replay, tasks):
                print(msg, flush=True)
    print(
        f"PASS {len(chosen)} upper bounds, {sum(r['package'] == HERE.name for r in chosen)} new, {sum(r['n'] in control.DIMS for r in chosen)} dual comparisons."
    )


if __name__ == "__main__":
    main()
