"""Recompute the proof corpus, the controlled comparisons and the two 1–96 tables."""

import argparse
import csv
import io
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import ROUND_FLOOR, localcontext
from decimal import Decimal as Dec
from hashlib import sha256
from statistics import median

from flint import fmpq as Q
from flint import fmpq_poly as Poly

import certificate as cert
import limit
from moments import EDGE, HERE, bounds, edge

if not __debug__:
    raise RuntimeError("Enable assertions to verify the proofs.")
SEED = edge.PREVIOUS
ORIGIN = HERE.parent / "natural_upper_20261230"
SCOPES = ("general", "lattice")
DIMS = {"general": range(46, 94), "lattice": (40, 41, *range(45, 97))}
STAGES = ("count", "moment", "tetrahedron")
RADIAL = {"laguerre", "mass", "C", "y"}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def baseline(folder):
    rows = read(folder / "bounds-1-96.csv")
    assert [int(r["n"]) for r in rows] == list(range(1, 97))
    return {int(r["n"]): r for r in rows}


OLD = baseline(EDGE)
BASE = baseline(SEED)
INITIAL = baseline(ORIGIN)


def data(path):
    return json.loads(path.read_bytes())


def ppm(u, v):
    return format(10**6 * (1 - Dec(u) / Dec(v)), ".10g")


def fraction(x):
    return Q(*Dec(x).as_integer_ratio())


def lower(q):
    with localcontext() as c:
        c.prec = 22
        c.rounding = ROUND_FLOOR
        result = str(Dec(int(q.p)) / Dec(int(q.q)))
    assert 0 < fraction(result) <= q
    return result


def source(n):
    path = EDGE / OLD[n]["witness"]
    rec = data(path)
    files = [path]
    if "source" in rec:
        files.append(EDGE / rec["source"])
        rec = dict(data(files[-1]), **{k: rec[k] for k in RADIAL})
    assert rec["dimension"] == n
    assert bool(rec["prices"]) == (OLD[n]["general_method"] == "shared edge")
    return rec, files


def compatible(n, rec, seed):
    assert rec["dimension"] == seed["dimension"] == n
    assert len(rec["laguerre"]) == 152 and rec["s0"] == seed["s0"]
    for k in ["powers", "radius"]:
        assert rec["plane"][k] == seed["plane"][k]
    assert len(rec["plane"]["A"]) == len(seed["plane"]["A"])


def evaluate(task):
    scope, n = task
    lattice = scope == "lattice"
    seed = data(SEED / scope / f"n{n}.json")
    assert not seed["prices"] and len(seed["laguerre"]) <= 152
    rows, limits, edges = [], [], []

    def report(arm, method, endpoint, cells, path):
        assert fraction(endpoint) > 0
        rows.append(
            {
                "scope": scope,
                "n": n,
                "arm": arm,
                "method": method,
                "upper": endpoint,
                "cells": cells,
                "path": path,
            }
        )
        return endpoint

    def floor(name, compared, winner, control, cases):
        path = f"dual/{name}/n{n}.json"
        if not (HERE / path).exists():
            return
        proof = data(HERE / path)
        for geom, extra in cases:
            q = limit.dual(n, Q(seed["s0"]), proof, geom, extra, lattice)
        assert q < fraction(control)
        dec = lower(q)
        assert Dec(dec) > Dec(winner)
        limits.append(
            {
                "scope": scope,
                "n": n,
                "comparison": compared,
                "degree": 151,
                "formula_floor": dec,
                "challenger_upper": winner,
                "separation_ppm": ppm(winner, dec),
                "path": path,
            }
        )

    trained = {}
    for arm in ["control", "trial"]:
        path = f"{scope}/{arm}/n{n}.json"
        rec = data(HERE / path)
        compatible(n, rec, seed)
        assert arm != "control" or not rec["prices"]
        method = "tetrahedron" if rec["prices"] else "harmonics"
        u, cells = cert.check(n, rec, lattice)
        trained[arm] = (rec, report(arm, method, u, cells, path))

    control, cu = trained["control"]
    trial, tu = trained["trial"]
    if trial["prices"] and Dec(tu) < Dec(cu):
        reference = min(cu, BASE[n][scope + "_upper"], key=Dec)
        floor(
            scope,
            "control cone",
            tu,
            reference,
            [(cert.matrices(r, lattice), Poly([])) for r in (control, seed)],
        )

    if not lattice:
        rec, _ = source(n)
        path = f"fixed/n{n}.json"
        patches = data(HERE / path)

        def patched(arm):
            patch = patches[arm]
            assert set(patch) == RADIAL
            out = dict(rec, **patch)
            compatible(n, out, seed)
            return out

        if not rec["prices"]:
            assert set(patches) == {"harmonics"}
            u, c = cert.check(n, patched("harmonics"), False)
            report("fixed", "harmonics", u, c, path)
        else:
            assert set(patches) == set(STAGES)
            geom, nodes = cert.geometry(n, rec, False)
            prev = rec["profile"]
            R, powers, _ = geom
            caps = [prev["caps"]] + [bounds(n, R, powers[0], prev, i) for i in [1, 2]]
            for x, y, z in zip(*caps, strict=True):
                a, k, t, L = x
                assert x[:2] == y[:2] == z[:2] and L == y[3] == z[3]
                assert Q(t) > Q(y[2]) > Q(z[2]) > 0
                edges.append(
                    {
                        "n": n,
                        "a": a,
                        "k": k,
                        "exponent": L,
                        "count": t,
                        "moment": y[2],
                        "tetrahedron": z[2],
                        "moment_over_count": lower(Q(y[2]) / Q(t)),
                        "tetrahedron_over_moment": lower(Q(z[2]) / Q(y[2])),
                    }
                )
            levels = []
            for stage, arm in enumerate(STAGES):
                r = patched(arm)
                r["profile"] = dict(prev, caps=caps[stage])
                extra = cert.surcharge(n, r, geom, stage)
                value, counts = edge.radial(n, r, *geom, extra)
                cells = "/".join(map(str, (*counts, *nodes)))
                u = report("fixed", arm, cert.ceiling(value), cells, path)
                levels.append((u, extra))
            for i, arm in enumerate(STAGES[:-1]):
                floor(
                    arm,
                    arm + " to " + STAGES[i + 1],
                    levels[i + 1][0],
                    levels[i][0],
                    [(geom, levels[i][1])],
                )
    return rows, limits, edges


def encode(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode()


def tables(results):
    evidence, limits, edges, matched, pairs, overview = [], [], [], [], [], []
    groups = {}
    for rows, floors, caps in results:
        scope, n = rows[0]["scope"], rows[0]["n"]
        groups[scope, n] = rows
        evidence.extend(rows)
        limits.extend(floors)
        edges.extend(caps)
        a, b = rows[:2]
        duals = {item["comparison"]: item["formula_floor"] for item in floors}
        pairs.append(
            {
                "scope": scope,
                "n": n,
                "control": a["upper"],
                "trial": b["upper"],
                "trial_method": b["method"],
                "trial_gain_ppm": ppm(b["upper"], a["upper"]),
                "control_cone_floor": duals.get("control cone", ""),
            }
        )
        if caps:
            c, m, t = [row["upper"] for row in rows[2:]]
            matched.append(
                {
                    "n": n,
                    "source": OLD[n]["witness"],
                    "previous": OLD[n]["general_upper"],
                    "count": c,
                    "moment": m,
                    "tetrahedron": t,
                    "moment_gain_ppm": ppm(m, c),
                    "tetrahedron_gain_ppm": ppm(t, m),
                    "count_floor": duals.get("count to moment", ""),
                    "moment_floor": duals.get("moment to tetrahedron", ""),
                }
            )
    for n, old in OLD.items():
        row = {"n": n}
        for scope in SCOPES:
            prefix = scope + "_"
            lo = old[prefix + "lower"]
            prior = old[prefix + "upper"]
            initial = INITIAL[n][prefix + "previous"]
            assert lo == BASE[n][prefix + "lower"] == INITIAL[n][prefix + "lower"]
            candidates = [
                {"arm": "inherited", "method": "previous", "upper": prior, "path": ""}
            ]
            candidates.extend(groups.get((scope, n), []))
            if scope == "lattice" and Dec(row["general_upper"]) < Dec(prior):
                candidates.append(
                    {
                        "arm": "general",
                        "method": row["general_method"],
                        "upper": row["general_upper"],
                        "path": row["general_witness"],
                    }
                )
            best = min(candidates, key=lambda x: Dec(x["upper"]))
            u = best["upper"]
            assert Dec(lo) <= Dec(u) <= Dec(prior) <= Dec(initial)
            for name, value in [
                ("lower", lo),
                ("before_dec30", initial),
                ("previous", prior),
                ("upper", u),
                ("gain_ppm", ppm(u, prior)),
                (
                    "dec30_gain_percent",
                    format((1 - Dec(u) / Dec(initial)) * 100, ".10g"),
                ),
                ("upper_over_lower", format(Dec(u) / Dec(lo), ".12g")),
                ("arm", best["arm"]),
                ("method", best["method"]),
                ("witness", best["path"]),
            ]:
                row[prefix + name] = value
        assert Dec(row["lattice_upper"]) <= Dec(row["general_upper"])
        overview.append(row)
    return {
        "results.csv": evidence,
        "limits.csv": limits,
        "caps.csv": edges,
        "matched.csv": matched,
        "pairs.csv": pairs,
        "bounds-1-96.csv": overview,
    }


def manifest(tables):
    files = set(tables)
    corpus = {r["path"] for name in ["results.csv", "limits.csv"] for r in tables[name]}
    assert corpus == {str(p.relative_to(HERE)) for p in HERE.rglob("*.json")}
    files.update(corpus)

    def include(path):
        files.add("../" + str(path.relative_to(HERE.parent)))

    for folder in (EDGE, SEED, ORIGIN):
        include(folder / "bounds-1-96.csv")
    for scope in SCOPES:
        for n in DIMS[scope]:
            include(SEED / scope / f"n{n}.json")
            if scope == "general":
                for p in source(n)[1]:
                    include(p)
    return "".join(
        f"{sha256((HERE / p).read_bytes()).hexdigest()}  {p}\n" for p in sorted(files)
    ).encode()


def show(outputs):
    for name, rows in outputs.items():
        print("PASS", name, len(rows))
    table = outputs["bounds-1-96.csv"]
    for scope in SCOPES:
        changed = [r for r in table if Dec(r[scope + "_gain_ppm"]) > 0]
        gains = [Dec(r[scope + "_gain_ppm"]) for r in changed]
        joint = [r["n"] for r in changed if r[scope + "_method"] == "tetrahedron"]
        print(
            scope,
            len(changed),
            "improved, median and max ppm",
            median(gains),
            max(gains),
        )
        print(scope, "tetrahedron", len(joint), *joint)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Regenerate the CSVs and digests after proof verification",
    )
    parser.add_argument(
        "--hashes",
        action="store_true",
        help="Check the inputs and tables by digest only",
    )
    parser.add_argument("dimensions", nargs="*", type=int)
    args = parser.parse_args()
    sums = HERE / "SHA256SUMS"
    if args.hashes:
        if args.write or args.dimensions:
            parser.error("Use --hashes on its own.")
        for line in sums.read_text().splitlines():
            digest, path = line.split("  ")
            assert sha256((HERE / path).read_bytes()).hexdigest() == digest, path
        print("PASS hashes only")
        return
    if args.dimensions and args.write:
        parser.error("Writing requires a complete run.")
    tasks = [
        (s, n)
        for s in SCOPES
        for n in DIMS[s]
        if not args.dimensions or n in args.dimensions
    ]
    if set(args.dimensions) - {n for s, n in tasks}:
        parser.error("No new witnesses in at least one requested dimension.")
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(evaluate, tasks))
    outputs = tables(results)
    if args.dimensions:
        for name, rows in outputs.items():
            subset = [r for r in read(HERE / name) if int(r["n"]) in args.dimensions]
            actual = [
                {k: str(v) for k, v in r.items()}
                for r in rows
                if r["n"] in args.dimensions
            ]
            assert actual == subset, name
        for r in outputs["results.csv"]:
            print("PASS", r["scope"], r["n"], r["arm"], r["method"], r["upper"])
        return
    for name, rows in outputs.items():
        buf = encode(rows)
        if args.write:
            (HERE / name).write_bytes(buf)
        assert (HERE / name).read_bytes() == buf, name
    digest = manifest(outputs)
    if args.write:
        sums.write_bytes(digest)
    assert sums.read_bytes() == digest
    show(outputs)


if __name__ == "__main__":
    main()
