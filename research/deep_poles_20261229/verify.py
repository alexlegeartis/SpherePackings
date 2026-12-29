"""Replay the numerical bounds with rational, interval and Arb arithmetic."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import tempfile

import catalog
from catalog import HERE, read
from flint import arb
from wide_stars_20261228 import control, verify as wide
from variable_poles_20261228 import verify as old


def replay(item):
    row, exe, sp2 = item
    n = row["n"]
    if row["package"] != HERE.name:
        previous = next(r for r in wide.catalog.read_index() if r["n"] == n)
        assert previous["upper"] == row["upper"]
        return wide.replay((previous, exe, sp2))
    w = wide.load(HERE, n, row["sha256"])
    upper = old.base.rational(row["upper"])
    value, center, boxes, triangles, radial = old.evaluate(w, exe)
    assert 0 < value < arb(upper)
    assert 0 < center < arb(old.base.rational(row["center_upper"]))
    message = (f"PASS {n}D  density < {row['upper']}  angular={boxes}, "
               f"star tests={triangles}, radial={radial}")
    if "floor" in row:
        prior = next(r for r in wide.catalog.read_index() if r["n"] == n)
        original = wide.load(wide.HERE.parent / prior["package"], n, prior["sha256"])
        price = old.base.rational(row.get("budget_price", "0"))
        floor = control.check(n, original, directory=HERE, price=price)
        assert floor > old.base.rational(row["floor"]) > upper
        message += f"  previous refit floor > {row['floor']}"
    return message


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", type=int, nargs="*")
    parser.add_argument("--sp2", type=Path)
    parser.add_argument("--crop-sp2", type=Path, help="5–7D checkout, separate from 16D")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--all", action="store_true", help="include the inherited proofs")
    parser.add_argument("--method", choices=("both", "integer", "interval"), default="both",
                        help="full proof method in 16D")
    args = parser.parse_args()
    rows = read(catalog.INDEX)
    new = catalog.audit(rows)
    selected = [r for r in rows if r["n"] in args.dims] if args.dims else (rows if args.all else new)
    dims = {r["n"] for r in selected}
    if set(args.dims) - dims or not dims or not 1 <= args.jobs <= 64:
        parser.error("Choose supported dimensions and 1 to 64 workers.")
    if dims.intersection({5, 6, 7}) and not (args.crop_sp2 or args.sp2):
        parser.error("Pass --crop-sp2 for 5–7D.")
    if not args.sp2 and 16 in dims:
        if args.dims or args.all:
            parser.error("The full 16D proof requires --sp2.")
        print("Skipping 16D. Use --sp2 to check the local inequalities.", flush=True)
        dims.remove(16)
    stars = [r for r in selected if r["n"] != 16 and r["n"] in dims]
    if stars:
        with tempfile.TemporaryDirectory() as work:
            exe = old.previous.checker(work) if max(dims) >= 9 else None
            tasks = [(r, exe, args.crop_sp2 or args.sp2) for r in stars]
            with ProcessPoolExecutor(max_workers=min(len(tasks), args.jobs)) as pool:
                for result in pool.map(replay, tasks):
                    print(result, flush=True)
    if 16 in dims:
        import sixteen
        sixteen.run(args.method, args.sp2, args.jobs)
    noun = "bound" if len(dims) == 1 else "bounds"
    print(f"PASS {len(dims)} upper {noun} for unrestricted packings")


if __name__ == "__main__":
    main()
