"""Generate or check the complete dated table of unrestricted endpoints."""

import argparse
import csv
import io
from decimal import Decimal as D
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from vertex_transfer_20261225 import verify as vertex
from contact_layers_20261225.verify import read, references


def pct(old, new):
    return 100 * (1 - D(new) / D(old))


def catalog():
    snapshot = read(HERE.parent / "cohn_listing_20261225/snapshot.json")[
        "unrestricted_table"
    ]
    earlier = {5: "0.504437298991825", 6: "0.400340361025", 7: "0.318601781967"}
    rows = [
        dict(dimension=n, upper=u, previous=earlier[n], cohn=snapshot[str(n)][0][4])
        for n, u in vertex.BOUNDS
    ]
    rows.extend(read(HERE / "results.json"))
    assert [r["dimension"] for r in rows] == [
        n for n in range(5, 49) if n not in (8, 24)
    ]
    log = (HERE / "replay.log").read_text().splitlines()
    out = [
        "# Strict unrestricted density bounds through 48D",
        "",
        "All 42 rows are below the corresponding [25 December 2026 listing](../cohn_listing_20261225/). The decreases compare upper bounds on occupied density. They do not measure the remaining gap to the best packing. Dimensions 1–4, 8 and 24 have exact values in that listing.",
        "",
        "[Download CSV](bounds.csv) · [Voronoi proof for 5–7D](../vertex_transfer_20261225/) · [Proof and replay for 9–48D](README.md) · [Centre densities and hashes](results.json)",
        "",
        "| Dimension | New strict upper | Cohn listing | Decrease vs listing | Prior project upper | Decrease vs project |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    data = io.StringIO()
    writer = csv.writer(data, lineterminator="\n")
    writer.writerow(
        [
            "dimension",
            "density_upper",
            "cohn_2026_12_25",
            "decrease_vs_cohn_percent",
            "previous_project_upper",
            "decrease_vs_project_percent",
        ]
    )
    for row in rows:
        n = row["dimension"]
        u, c, p = row["upper"], row["cohn"], row["previous"]
        assert D(u) < min(D(p), D(c)) and c == snapshot[str(n)][0][4]
        if n > 7:
            assert (p, c) == references(n)
            assert (
                f"PASS {n}D unrestricted density < {u}  center density < {row['center_upper']}"
                in log
            )
        else:
            assert f"| {n} | {u} | {c} |" in (vertex_path / "README.md").read_text()
        writer.writerow([n, u, c, f"{pct(c,u):.12g}", p, f"{pct(p,u):.12g}"])
        out.append(f"| {n} | {u} | {c} | {pct(c,u):.7g}% | {p} | {pct(p,u):.7g}% |")
    out += [
        "",
        "The project baseline uses the [14 December estimates](../cohn_listing_20261225/) in 5–7D, [compact profiles](../compact_profiles_20261212/) in 9D and 16D, [nine nested counts](../nested_counts_37_20261225/) in 37D and the [two-shell release](../two_shells_20261225/) elsewhere. All percentage calculations use the full displayed endpoints.",
        "",
    ]
    gains = [pct(r["cohn"], r["upper"]) for r in rows]
    print(
        f"42 rows, median {median(gains):.6f}%, maximum {max(gains):.6f}% in {rows[gains.index(max(gains))]['dimension']}D"
    )
    return "\n".join(out), data.getvalue()


vertex_path = HERE.parent / "vertex_transfer_20261225"
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    vertex.run()
    table, data = catalog()
    csv_path = HERE / "bounds.csv"
    path = HERE / "BOUNDS.md"
    if args.write:
        path.write_text(table)
        csv_path.write_text(data)
    else:
        assert path.read_text() == table
        assert csv_path.read_text() == data
