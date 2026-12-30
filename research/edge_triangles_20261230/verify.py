"""Replay the matched comparisons, dual limits, and 1-96D summary."""

import argparse
import csv
import io
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from hashlib import sha256

from flint import arb

import control
import edge
from edge import HERE, PREVIOUS

SERIES = {
    "main": tuple(range(46, 94)),
    "short": (47, 58, 73, 79, 82),
    "long": (47, 58, 73, 79, 82),
    "fine": (50, 71, 72),
    "local": (58,),
}
ARMS = ("control", "relaxed")


def ceiling(x):
    """Round strictly upward to 18 significant digits."""
    assert x > 0
    e = 17 - Decimal(str(float(x))).adjusted()
    k = int((x * 10**e).upper().ceil().unique_fmpz())
    upper = str(Decimal(k).scaleb(-e))
    assert x < arb(edge.compact.base.rational(upper))
    return upper


def lower(x):
    """Round the certified rational floor toward minus infinity for display."""
    q = Fraction(x)
    with localcontext() as c:
        c.prec = 21
        c.rounding = ROUND_FLOOR
        result = str(Decimal(q.numerator) / Decimal(q.denominator))
    assert 0 < Fraction(result) <= q
    return result


def witnesses(n):
    for series, dims in SERIES.items():
        if n in dims:
            for arm in ARMS:
                yield f"{series}/{arm}/n{n}.json"


def digest(path):
    return sha256((HERE / path).read_bytes()).hexdigest()


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def evaluate(n, stored=None):
    rows, controls = [], []
    previous = json.loads((PREVIOUS / "general" / f"n{n}.json").read_bytes())
    records = {}

    def check(path, record, series, arm):
        assert record["dimension"] == n
        assert record["s0"] == previous["s0"]
        for field in ("radius", "powers"):
            assert record["plane"][field] == previous["plane"][field]
        assert len(record["plane"]["A"]) == len(previous["plane"]["A"])
        joint = bool(record["prices"])
        assert not joint or arm in ("relaxed", "edge")
        if not joint:
            assert "profile" not in record and "positive_triangle" not in record
        method = "shared edge" if joint else "harmonics"
        if stored is None:
            value, cells = (
                edge.check(n, record)
                if joint
                else edge.harmonic.check(n, record, False)
            )
            endpoint = ceiling(value)
            counts = "/".join(map(str, cells))
        else:
            endpoint, counts = stored[path]["upper"], stored[path]["cells"]
        rows.append(
            {
                "n": str(n),
                "series": series,
                "arm": arm,
                "method": method,
                "upper": endpoint,
                "cells": counts,
                "path": path,
                "sha256": digest(path),
            }
        )

    for path in witnesses(n):
        series, arm, _ = path.split("/")
        record = json.loads((HERE / path).read_bytes())
        assert len(record["laguerre"]) == len(previous["laguerre"])
        if not record["prices"]:
            controls.append(record)
        records[path] = record
        check(path, record, series, arm)

    def limit(path, degree):
        if not (HERE / path).exists():
            return []
        winner = min(rows, key=lambda row: Decimal(row["upper"]))
        assert winner["method"] == "shared edge"
        proof = json.loads((HERE / path).read_bytes())
        assert len(proof["nodes"]) == degree + 1
        floor = lower(proof["floor"])
        if stored is None:
            assert control.dual(controls, previous, proof) > edge.compact.base.rational(
                winner["upper"]
            )
        assert Decimal(winner["upper"]) < Decimal(floor)
        for row in rows:
            if row["method"] == "harmonics":
                assert Decimal(floor) < Decimal(row["upper"])
        prior = PREVIOUS / "general" / f"n{n}.json"
        return [
            {
                "n": str(n),
                "degree": str(degree),
                "lower": floor,
                "path": path,
                "sha256": digest(path),
                "previous_sha256": sha256(prior.read_bytes()).hexdigest(),
            }
        ]

    limits = limit(f"dual/n{n}.json", len(previous["laguerre"]) - 1)
    original = list(rows)
    for arm, method in [("harmonics", "harmonics"), ("edge", "shared edge")]:
        pool = [r for r in original if r["method"] == method]
        if not pool:
            continue
        path = f"degree151/{arm}/n{n}.json"
        patch = json.loads((HERE / path).read_bytes())
        source = min(pool, key=lambda r: Decimal(r["upper"]))["path"]
        assert patch.pop("source") == source
        assert patch.pop("margin") > 0
        assert (
            set(patch) == {"laguerre", "y", "C", "mass"}
            and len(patch["laguerre"]) == 152
        )
        check(path, dict(records[source], **patch), "degree151", arm)
    limits.extend(limit(f"degree151/dual/n{n}.json", 151))
    return n, rows, limits


def decrease(after, before):
    return format(100 * (1 - Decimal(after) / Decimal(before)), ".10g")


def tables(results):
    old = read(PREVIOUS / "bounds-1-96.csv")
    assert [int(r["n"]) for r in old] == list(range(1, 97))
    rows, limits, pairs, bounds = [], [], [], []
    by_n = {n: (group, limit) for n, group, limit in results}
    assert sorted(by_n) == list(SERIES["main"])
    for prev in old:
        n = int(prev["n"])
        start = prev["general_upper"]
        upper, source, method = start, "previous", "previous"
        same = start
        reference, floor, gain = "", "", ""
        if n in by_n:
            group, limit = by_n[n]
            rows.extend(group)
            limits.extend(limit)
            for name in SERIES:
                batch = [r for r in group if r["series"] == name]
                if not batch:
                    continue
                a, b = batch
                assert (a["arm"], b["arm"]) == ARMS
                pairs.append(
                    {
                        "n": n,
                        "series": name,
                        "previous": start,
                        "control": a["upper"],
                        "relaxed": b["upper"],
                        "relaxed_method": b["method"],
                        "relaxed_vs_control_percent": decrease(b["upper"], a["upper"]),
                    }
                )
            same = min(
                [start] + [r["upper"] for r in group if r["series"] != "degree151"],
                key=Decimal,
            )
            winner = min(group, key=lambda r: Decimal(r["upper"]))
            if Decimal(winner["upper"]) < Decimal(start):
                upper, source, method = (winner[k] for k in ("upper", "path", "method"))
            assert len(limit) == (2 if method == "shared edge" else 0), n
            reference = min(
                [start] + [r["upper"] for r in group if r["method"] == "harmonics"],
                key=Decimal,
            )
            floor = limit[-1]["lower"] if limit else ""
            gain = decrease(upper, reference)
            if floor:
                assert Decimal(upper) < Decimal(floor) < Decimal(reference)
            assert Decimal(upper) <= Decimal(same) < Decimal(start)
        ratio = format(Decimal(upper) / Decimal(prev["general_lower"]), ".11g")
        bounds.append(
            {
                "n": n,
                "general_lower": prev["general_lower"],
                "general_previous": start,
                "general_same_degree": same,
                "general_upper": upper,
                "general_decrease_percent": decrease(upper, start),
                "general_upper_over_lower": ratio,
                "general_method": method,
                "witness": source,
                "general_control_upper": reference,
                "general_vs_control_percent": gain,
                "control_formula_floor_d151": floor,
                "lattice_lower": prev["lattice_lower"],
                "lattice_upper": prev["lattice_upper"],
                "lattice_upper_over_lower": prev["lattice_upper_over_lower"],
            }
        )
    return {
        "results.csv": rows,
        "limits.csv": limits,
        "pairs.csv": pairs,
        "bounds-1-96.csv": bounds,
    }


def encode(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, choices=range(46, 94))
    parser.add_argument("--jobs", type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--write", action="store_true", help="Regenerate all tables after full replay"
    )
    mode.add_argument(
        "--tables-only", action="store_true", help="Check tables and hashes only"
    )
    opt = parser.parse_args()
    if opt.dimensions and (opt.write or opt.tables_only):
        parser.error("Table operations require the full range.")
    dims = opt.dimensions or SERIES["main"]
    if opt.tables_only:
        stored = {r["path"]: r for r in read(HERE / "results.csv")}
        results = [evaluate(n, stored) for n in dims]
    else:
        with ProcessPoolExecutor(max_workers=opt.jobs) as pool:
            results = list(pool.map(evaluate, dims))
    if opt.dimensions:
        saved = read(HERE / "results.csv")
        limits = read(HERE / "limits.csv")
        for n, rows, limit in results:
            assert [r for r in saved if int(r["n"]) == n] == rows
            assert [r for r in limits if int(r["n"]) == n] == limit
            for r in rows:
                print("PASS", n, r["series"], r["arm"], r["method"], r["upper"])
            for item in limit:
                print("PASS", n, "control cone floor", item["degree"], item["lower"])
        return
    outputs = tables(results)
    expected = {
        r["path"] for name in ("results.csv", "limits.csv") for r in outputs[name]
    }
    assert expected == {str(p.relative_to(HERE)) for p in HERE.rglob("n*.json")}
    for name, rows in outputs.items():
        if opt.write:
            (HERE / name).write_bytes(encode(rows))
        else:
            assert (HERE / name).read_bytes() == encode(rows), name
    if opt.tables_only:
        print("PASS tables and digests only")
    else:
        print("PASS", len(outputs["results.csv"]), "upper certificates")
        print("PASS", len(outputs["pairs.csv"]), "pairs before degree 151")
        print("PASS", len(outputs["limits.csv"]), "dual limits")
    for method in ("shared edge", "harmonics"):
        dims = [
            r["n"] for r in outputs["bounds-1-96.csv"] if r["general_method"] == method
        ]
        print(method, len(dims), *dims)


if __name__ == "__main__":
    main()
