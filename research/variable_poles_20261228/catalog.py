"""Generate or check the dated comparisons. Uses only Python's standard library."""

import argparse
import csv
import json
import re
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import median

HERE = Path(__file__).parent.resolve()
COHN = "63a69be79c9df8c1ad29cbcdb07e7aac3bc06f3165a45e5dab4704a211d20308"
URBAN = "8770609bef082d173605ae9c6865efb98a8abb50cddda832b39fba74dfa0aba0"
if not __debug__:
    raise RuntimeError("Enable assertions.")


def read(path):
    return json.loads((HERE / path).read_bytes())


def previous():
    voronoi = (HERE.parent / "vertex_transfer_20261225/README.md").read_text()
    old = {
        int(n): x
        for n, x in re.findall(r"^\| ([567]) \| (0\.\d+) \|", voronoi, re.MULTILINE)
    }
    assert sorted(old) == [5, 6, 7]
    old.update(
        {
            r["dimension"]: r["upper"]
            for r in read("../contact_layers_20261225/results.json")
        }
    )
    old.update(
        {r["n"]: r["upper"] for r in read("../weighted_stars_20261225/results.json")}
    )
    return old


def match_sources(rows, cohn, sp2):
    if cohn:
        document = cohn.read_bytes().rstrip(b"\r\n")
        assert sha256(document).hexdigest() == COHN
        seen = {}
        for html in document.decode().split("</tr>"):
            cells = re.findall(r"<td>(.*?)</td>", html)
            if len(cells) == 7 and cells[0].isdigit():
                seen[int(cells[0])] = (cells[4], cells[6])
        for r in rows:
            value, refs = seen[r["n"]]
            assert value == r["cohn"] and refs.endswith(
                f"""#{r["reference"]}">{r["reference"]}</a>]"""
            )
    if sp2:
        sp2 = sp2.resolve()
        path = sp2 / "sprint/results.csv"
        assert sha256(path.read_bytes()).hexdigest() == URBAN
        data = {
            int(r["dimension"]): r
            for r in csv.DictReader(path.read_text().splitlines())
        }
        for row in rows:
            n = row["n"]
            assert data[n]["density_strict_upper"] == row["urban"]
            if n > 7:
                check_inputs(n, sp2, read(path.parent / data[n]["witness"]))


def check_inputs(n, sp2, source):
    """Trace angular profiles and the additional Gram matrices to sp2."""
    proof = read(f"proofs/d{n}.json")
    for key in ("split", "knots", "phi", "gegenbauer", "between", "long"):
        if key not in source:
            package = (
                "compact_profiles_20261212"
                if n <= 12 or n == 16
                else "two_shells_20261225"
            )
            source[key] = read(f"../{package}/certificates/d{n}.json")[key]
        assert proof[key] == source[key], (n, key)
    caps = source.get("caps", []) + [s["cap"] for s in source.get("pooled", [])]
    targets = {
        s["file"] for s in proof["stars"] if s["file"].startswith(HERE.name + "/gram/")
    }
    for cap in caps:
        if "source" in cap:
            path = sp2 / "bounds/caps" / cap["source"]
            if not path.is_file():
                continue
            cap = read(path)
        g = cap.get("base", cap)
        packed = {
            "s0": g["s0_hex"],
            "b": g["b"]["b11"],
            "aux": g["a"],
            "upper": [
                [row[i:] for i, row in enumerate(block["entries"])] for block in g["G"]
            ],
        }
        targets = {name for name in targets if read(HERE.parent / name) != packed}
    assert not targets, (n, targets)


def percent(x):
    z = int(x * 10**6)
    return f"{z // 10**6}.{z % 10**6:06}"


def render(rows):
    assert [r["n"] for r in rows] == [n for n in range(5, 49) if n not in (8, 24)]
    assert sum(r["reference"] == 38 for r in rows) == 31
    old = previous()
    table = []
    output = StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(
        [
            "n",
            "strict_upper",
            "urban",
            "previous_project",
            "cohn_display",
            "cohn_reference",
            "percent_below_best_floor",
            "percent_below_urban_floor",
            "percent_below_project_floor",
        ]
    )
    gains = []
    for r in rows:
        n = r["n"]
        assert old[n] == r["previous"]
        v, u, p, c = [Fraction(r[k]) for k in ("upper", "urban", "previous", "cohn")]
        best = min(u, p)
        assert 0 < v < best <= c <= best + Fraction(1, 10**16)
        assert r["reference"] == (38 if u < p else 27)
        relative = [100 * (1 - v / a) for a in (best, u, p)]
        gains.append(relative[0])
        writer.writerow(
            [
                n,
                r["upper"],
                r["urban"],
                r["previous"],
                r["cohn"],
                r["reference"],
                *map(percent, relative),
            ]
        )
        table.append(
            f"| {n} | {r['urban']} | {r['previous']} | **{r['upper']}** | "
            f"{percent(relative[0])}% | {percent(relative[1])}% |"
        )
    text = f"""# Upper bounds for unrestricted packing density through 48D

[Proof](PROOF.md) · [Dimensions 5–7](EXTERIOR.md) · [Replay](README.md#replay) · [CSV](bounds.csv) · [JSON](results.json)

On 28 December 2026 [Cohn's unrestricted table](https://cohn.mit.edu/sphere-packing/)
credited [J. Urban](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/results.csv)
in 31 of these dimensions and this project in 11. The last two columns give
percentage decreases from the better of the two source endpoints and
from Urban alone. Each percentage is rounded down to six places. The median
decrease from the better endpoint is **{percent(median(gains))}%**.

All entries use occupied volume fraction. Smaller upper bounds are stronger.
The project column uses the [Voronoi](../vertex_transfer_20261225/),
[contact-layer](../contact_layers_20261225/results.json) and
[weighted](../weighted_stars_20261225/results.json) releases. The CSV also
records the displayed decimals in Cohn's table, which are sometimes rounded
up. The references describe the dated comparison. The new results await
independent review.

| Dimension | Urban | Previous project | New strict upper | Below better endpoint | Below Urban |
| ---: | ---: | ---: | ---: | ---: | ---: |
"""
    return {
        "BOUNDS.md": text + "\n".join(table) + "\n",
        "bounds.csv": output.getvalue(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--cohn", type=Path, help="HTML from the dated comparison")
    parser.add_argument("--sp2", type=Path)
    args = parser.parse_args()
    rows = read("results.json")
    match_sources(rows, args.cohn, args.sp2)
    for name, value in render(rows).items():
        if args.write:
            (HERE / name).write_text(value)
        else:
            assert (HERE / name).read_text() == value, name
    print("PASS 42 comparisons, including 31 Urban rows and 11 project rows.")


if __name__ == "__main__":
    main()
