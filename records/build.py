"""Rebuild or verify the density chronology, CSV and scalable chart."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import date
import io

from chart import draw
from references import source_link
from history import contributor
from history import (DIMS, END, HERE, REPO, START, check_releases, density, gain,
                     opening_bounds, percent, replay, rows)

BLOCKS = [range(i, i + 24) for i in (1, 25, 49, 73)]


def path(d):
    i = (d - 1) // 24 * 24 + 1
    return f"{i}-{i+23}.md"


def jump(d):
    return f"[{d}D]({path(d)}#{d}d)"


def nav(dims):
    return " &ensp; ".join(jump(d) for d in dims)


def dates():
    first, last = map(date.fromisoformat, (START, END))
    return first.strftime("%d %B %Y") + " through " + last.strftime("%d %B %Y")


def scoreboard(archive, opening):
    dimensions = defaultdict(list)
    ranking = []
    for d, steps in archive.items():
        for event in steps:
            if event.kind == "race":
                dimensions[event.credit].append(d)
        if steps[-1].kind == "race":
            ranking.append((d, steps[-1].q / opening[d]))
    totals = [(who, len(ds), len(set(ds)), sum(archive[d][-1].credit == who for d in set(ds)))
              for who, ds in dimensions.items()]
    return (sorted(totals, key=lambda row: -row[1]),
            sorted(ranking, key=lambda row: -row[1]))


def comparison(q, low, high):
    if low == high:
        return percent(q / low)
    return f"{percent(q / high)} to {percent(q / low)}"


def description(e):
    if e.kind == "race":
        return f"[{e.method}]({e.source}) ([{e.key[:7]}]({REPO}/commit/{e.key}))"
    if e.kind == "product":
        powers = Counter(map(int, e.key.split("+")))
        factors = [jump(d) if n == 1 else f"({jump(d)})<sup>{n}</sup>"
                   for d, n in powers.items()]
        return f"[Product]({e.source}) " + " × ".join(factors)
    if e.kind in ("formula", "start"):
        return f"[{e.method}]({e.source})"
    names = {
        "codes": {10: "P₁₀a", 11: "P₁₁a", 13: "P₁₃a"},
        "kz": {5: "D₅", 6: "E₆", 7: "E₇", 8: "E₈", 9: "Λ₉"},
        "ls71": {36: "Λ₃₆", 40: "Λ₄₀", 60: "P₆₀p", 64: "P₆₄c"},
        "leech64": {24: "Early 24D packing"},
        "leech67": {22: "Λ₂₂", 23: "Λ₂₃", 24: "Leech lattice"},
        "old": {37: "D₃₇", 38: "D₃₈"},
        "vardy": {27: "B*₂₇", 28: "B*₂₈", 29: "B*₂₉", 30: "T₃₀"},
    }
    method = names.get(e.key, {}).get(e.d, e.method)
    return f"[{method}](REFERENCES.md#{e.key})"


def time_label(e):
    if e.kind == "race":
        return e.when[:10]
    if e.kind in ("derived", "product"):
        return f"{e.when} inputs"
    if e.kind == "witness":
        return f"Documented {e.when}"
    return e.when or "Start"


def transitions(steps, high):
    """Provide the previous interval on the first race step in each dimension."""
    for i, e in enumerate(steps):
        if i == 0:
            yield e, None, None
            continue
        prev = steps[i-1]
        first = e.kind == "race" and prev.kind != "race"
        yield e, prev.q, high[e.d] if first else prev.q


def timeline(archive, dims, opening, high):
    links = "[Overview](README.md) &emsp; [Sources](REFERENCES.md) &emsp; [How to read the dates](SOURCES.md) &emsp; [CSV](chronology.csv)"
    out = [f"# Sphere packing lower bounds in {dims.start}–{dims.stop-1}D", "", links, "",
           "Δ is the fraction of space occupied by the balls. Each gain uses the previous row. "
           "The first race gain is shown as a range when the old source gives only an interval.", "",
           "**Inputs** marks the date of the ingredients for a later calculation. **Documented** dates the cited evidence. The result may be older. "
           "The grid, products and other deductions carry no historical priority claim. "
           "The race starts on " + START + ". Times in the CSV use Moscow time.", "",
           nav(dims[:12]), "", nav(dims[12:]), ""]
    for d in dims:
        steps = archive[d]
        changes = sum(e.kind == "race" for e in steps)
        out.extend([f"## {d}D", "", f"[Lattice lower](LATTICE-LOWER.md#{d}d) &emsp; "
                    f"[Lattice upper](LATTICE-UPPER.md#{d}d) &emsp; [General upper](UPPER.md#{d}d)", ""])
        if d == 3:
            out += ["[Hales traces the pyramid arrangement](https://assets.cambridge.org/97805216/17703/excerpt/9780521617703_excerpt.pdf) "
                    "to a formula for counting a finite stack in the Āryabhaṭīya around 499 CE. "
                    "Harriot studied cannonball piles in the late 1500s. Kepler described the close packing in 1611. "
                    "The first two references concern finite piles and receive no separate density gain.", ""]
        if changes:
            delta = comparison(steps[-1].q, opening[d], high[d])
            out.extend([f"**{delta}** over the opening comparison in {changes} race "
                        f"{'increase' if changes == 1 else 'increases'}", ""])
        out += ["| Date | Occupied Δ at least | Gain | Source or contributor | Construction |",
                "|:--|--:|--:|:--|:--|"]
        for e, low, upper in transitions(steps, high):
            change = comparison(e.q, low, upper) if low else "—"
            credit = e.credit or ("Derived" if e.kind == "product" else "Elementary")
            if e.kind == "race":
                credit = f"**{credit}**"
            out.append(f"| {time_label(e)} | {density(d, e.q)} | {change} | {credit} | {description(e)} |")
        out.append("")
        if d in (11, 26, 30, 33, 38, 53, 55, 66, 82, 88, 89):
            out.extend([f"[Notes on the {d}D comparison](SOURCES.md#decisions-on-individual-results)", ""])
    return "\n".join(out + [links, ""])


def export(archive, high):
    output = io.StringIO()
    w = csv.writer(output, lineterminator="\n")
    w.writerow(["dimension", "step", "date_msk_or_input", "kind", "credit_or_inputs",
                "method", "previous_center_squared", "previous_center_squared_upper",
                "center_squared", "occupied_lower", "gain_percent_min_approx",
                "gain_percent_max_approx", "source_id_or_commit", "source"])
    for d, steps in archive.items():
        for i, (e, lo, hi) in enumerate(transitions(steps, high)):
            w.writerow([d, i, e.when, e.kind, e.credit, e.method, lo, hi, e.q,
                        density(d, e.q), f"{gain(e.q/hi):.12g}" if hi else "",
                        f"{gain(e.q/lo):.12g}" if lo else "", e.key, e.source])
    return output.getvalue()


def references(archive):
    used = defaultdict(list)
    for d, steps in archive.items():
        for e in steps:
            used[e.key].append(d)
    out = ["# Dated sources for sphere packing lower bounds", "",
           "[Timelines](README.md) &emsp; [Method and exceptions](SOURCES.md) &emsp; [Input data](literature.csv)", "",
           "The dimension links lead to strict increases in this reconstruction. "
           "An input date belongs to the underlying construction. A witness dates the surviving evidence. The result may be older. "
           "The general existence bounds and product calculations are described [separately](SOURCES.md#existence-bounds).", ""]
    for r in rows("literature.csv"):
        key = r["id"]
        source = source_link(r["kind"].capitalize() + " source", r["source"])
        out.extend([f'<a id="{key}"></a>', "",
                    f'### {r["credit"]}, {r["method"]} ({r["date"]})', "",
                    f'{source} &emsp; {nav(used[key]) or "No strict increase"}', "",
                    r["note"], ""])
    return "\n".join(out)


def overview(archive, opening, high, totals, ranking):
    out = ["# Sphere packing lower bounds in dimensions 1–96", "",
           "[Lattice lower bounds](LATTICE-LOWER.md) &emsp; [Lattice upper bounds](LATTICE-UPPER.md) &emsp; "
           "[Unrestricted upper bounds](UPPER.md)", "",
           "[By dimension](#by-dimension) &emsp; [Dated sources](REFERENCES.md) &emsp; [Chronology (CSV)](chronology.csv) &emsp; "
           "[Counting rules](SOURCES.md) &emsp; [Current catalog](../LOWER_BOUNDS_1_96.md)", "",
           f"From {dates()}, the archive records **{sum(row[1] for row in totals)} strict increases** "
           f"in **{len(ranking)} dimensions**. Each compares the occupied fraction with the best earlier "
           "unrestricted lower bound in the archive. A new lattice counts when it also improves that bound.", "",
           "![Occupied fractions and relative increases in 1–96 dimensions](lower-bounds.svg)", "",
           "## Contributors", "",
           "| Contributor | Increases | Dimensions improved | Dimensions still leading |",
           "|:--|--:|--:|--:|"]
    for who, count, dims, held in totals:
        out.append(f"| {contributor(who)} | {count} | {dims} | {held} |")
    out += ["", "A dimension can change hands. For instance, both small project improvements in "
            f"{jump(11)} count before Cohn’s alternating slabs. The {jump(26)} replay gives Kummer one "
            f"increase. Matching Vardy in {jump(30)} contributes none. Gains across dimensions are never added.", "",
            "[Race inputs and evidence](reports.csv) &emsp; [Dates, withdrawals and ties](SOURCES.md#decisions-on-individual-results)", "",
            "## Largest gains by dimension", "",
            "| Dimension | Opening Δ | Latest Δ | Relative gain |",
            "|:--|--:|--:|--:|"]
    for d, _ in ranking[:12]:
        q = archive[d][-1].q
        out.append(f"| {jump(d)} | {density(d, opening[d])} | {density(d, q)} | "
                   f"**{comparison(q, opening[d], high[d])}** |")
    out += ["", "## By dimension", "",
            "Follow a dimension to see its starting grid, earlier constructions, derived guarantees and race results. "
            "For example, the timing of the 39D records depends on [two versions of the same preprint](25-48.md#39d). "
            "The historical reconstruction is incomplete, especially above 48D. "
            "Products, general theorems and sections evaluated from earlier sources are labelled separately.", ""]
    for block in BLOCKS:
        out += [f"### [{block.start}–{block.stop-1}D]({path(block.start)})", "",
                nav(block[:12]), "", nav(block[12:]), ""]
    out += ["## All dimensions", "",
            "Δ is a lower bound on occupied volume. Percentages use unrounded values. "
            "Intervals reflect the precision of earlier guarantees. A dash means no change during the race.", "",
            "| Dimension | Latest Δ | Race gain | Increases | Last construction in the chain |",
            "|:--|--:|--:|--:|:--|"]
    for d, steps in archive.items():
        e = steps[-1]
        change = comparison(e.q, opening[d], high[d])
        count = sum(x.kind == "race" for x in steps)
        out.append(f"| {jump(d)} | {density(d, e.q)} | {change} | {count} | {e.method} |")
    return "\n".join(out + ["", "[Rebuild and verify](SOURCES.md#updating-the-history)", ""])


def outputs(archive):
    opening, high = opening_bounds()
    totals, ranking = scoreboard(archive, opening)
    files = {"README.md": overview(archive, opening, high, totals, ranking),
             "REFERENCES.md": references(archive),
             "chronology.csv": export(archive, high),
             "lower-bounds.svg": draw(archive, opening, totals, ranking)}
    for dims in BLOCKS:
        files[path(dims.start)] = timeline(archive, dims, opening, high)
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the committed outputs")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification needs Python assertions enabled")
    archive = replay()
    n = check_releases(archive)
    import series

    files = outputs(archive)
    files.update(series.outputs(archive))
    for name, content in files.items():
        target = HERE / name
        if args.write:
            target.write_bytes(content.encode())
        elif not target.exists() or target.read_bytes() != content.encode():
            raise SystemExit(f"Stale {name}. Run python3 records/build.py --write")
    total = sum(e.kind == "race" for steps in archive.values() for e in steps)
    print(f"Verified {len(archive)} dimensions, {n} catalog releases, {total} race increases.")
