"""Generate the three companion histories and their machine-readable editions."""

from collections import defaultdict
import csv
from decimal import Decimal, ROUND_CEILING, localcontext
import io
import re

import chart
import lattice
import overview
import upper
from references import source_link
from build import dates, export, path, scoreboard, time_label, transitions
from history import contributor
from history import DIMS, Q, START, data, density, percent

NAV = ("[General lower](README.md) &emsp; [Lattice lower](LATTICE-LOWER.md) &emsp; "
       "[Lattice upper](LATTICE-UPPER.md) &emsp; [General upper](UPPER.md) &emsp; [Methods](METHODS.md)")


def decimal(q, digits=18):
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = ROUND_CEILING
        return str(Decimal(q.numerator)/q.denominator)


def reduction(new, old):
    return 100*(1-new/old)


def display(p):
    return f"{Decimal(p.numerator)/p.denominator:.6g}%"


def index(a, scope):
    lines = ["## By dimension", "", "Select a dimension for the full chain and its sources.", "",
             "| Dimension | Latest Δ | Last change | Source | Steps |", "|--:|--:|:--|:--|--:|"]
    for d, steps in a.items():
        e = steps[-1]
        q = decimal(e.q) if scope else density(d, e.q)
        value = f"[{d}D](#{d}d) | {q} | {e.when[:10] or 'Start'} | {contributor(e.credit) or 'Elementary'}"
        lines.append(f"| {value} | {len(steps)-1} |")
    return lines


def heading(d):
    return ["", f"## {d}D", "", f"[Index](#by-dimension) &emsp; [General lower]({path(d)}#{d}d)"
            f" &emsp; [Lattice lower](LATTICE-LOWER.md#{d}d) &emsp; [Lattice upper](LATTICE-UPPER.md#{d}d)"
            f" &emsp; [General upper](UPPER.md#{d}d)", ""]


def lower_page(a, high, totals, ranking):
    n = sum(row[1] for row in totals)
    dims = len(ranking)
    out = ["# Lattice packing lower bounds in dimensions 1–96", "", NAV, "",
           f"From {dates()}, the archive records **{n} strict increases in {dims} dimensions**. "
           "Each step must beat the best earlier lattice. Periodic packings with several translates "
           "require separate evidence that the full set of centers is a lattice.", "",
           "[By dimension](#by-dimension) &emsp; [Full history (CSV)](lattice-lower.csv) &emsp; "
           "[Historical inputs](REFERENCES.md) &emsp; [Race evidence](lattice-reports.csv)", "",
           "![Occupied fractions and relative gains for lattices](lattice-lower.svg)", "",
           "## Contributors", "",
           "| Contributor | Increases | Dimensions | Still leading |", "|:--|--:|--:|--:|",
           *(f"| {contributor(who)} | {count} | {dim} | {held} |" for who, count, dim, held in totals), "",
           "## Largest gains by dimension", "",
           "Conservative changes from the opening lattice bound. Products use the date of their latest input.", "",
           "| Dimension | Increase |", "|--:|--:|"]
    out += [f"| [{d}D](#{d}d) | {percent(q)} |" for d, q in ranking[:10]]
    out.extend(["", *index(a, None)])
    for d, steps in a.items():
        out += heading(d) + ["| Date | Occupied lower | Gain | Contributor or input | Evidence |",
                             "|:--|--:|--:|:--|:--|"]
        for e, lo, hi in transitions(steps, high):
            delta = percent(e.q/hi) if hi else "—"
            who = e.credit or ("Product" if e.kind == "product" else "Elementary")
            out.append(f"| {time_label(e)} | {density(d, e.q)} | {delta} | {who} | {source_link(e.method, e.source)} |")
    return "\n".join(out)+"\n"


def upper_totals(a, scope):
    direct = defaultdict(list)
    inherited = derived = 0
    ranking = []
    for d, steps in a.items():
        window = [e for e in steps if e.when >= START]
        for e in window:
            if e.scope != scope:
                inherited += 1
            elif e.kind == "derived":
                derived += 1
            else:
                direct[e.credit].append(d)
        if len(window) > 1:
            ranking.append((reduction(window[-1].q, window[0].q), d))
    return direct, inherited, derived, sorted(ranking, reverse=True)


def upper_page(a, scope, name):
    title = "Lattice" if scope == upper.LAT else "Unrestricted"
    counts, inherited, derived, ranking = upper_totals(a, scope)
    n = sum(map(len, counts.values()))
    dims = len(set().union(*counts.values()))
    out = [f"# {title} packing upper bounds in dimensions 1–96", "", NAV, "",
           f"From {dates()}, **{n} direct decreases in {dims} dimensions**. "
           "The comparison uses the previous occupied fraction in the same dimension and class. "
           "External dates can be dates of observation. Recent proposals await independent review.", ""]
    if scope == upper.LAT:
        out += [f"**{inherited} additional decreases** follow from unrestricted bounds. "
                f"**{derived}** follows from Mordell’s inequality. Neither adds to the contributor totals.", ""]
    out += ["The [four studies of 30 December](../HISTORY.md#december-2026) are numbered in "
            "comparison order. Each study contributes at most one decrease per dimension here.", ""]
    out += [f"[By dimension](#by-dimension) &emsp; [Full history (CSV)]({name}.csv) &emsp; "
            "[Input reports](upper-reports.csv) &emsp; [Evidence and dates](METHODS.md#upper-evidence)", "",
            "![Upper bounds and relative difference between classes](upper-bounds.svg)", "",
            "## Contributors", "", "| Contributor | Direct decreases | Dimensions | Still leading directly |",
            "|:--|--:|--:|--:|"]
    for who, ds in sorted(counts.items(), key=lambda it: -len(it[1])):
        held = sum(a[d][-1].credit == who and a[d][-1].scope == scope for d in set(ds))
        out.append(f"| {contributor(who)} | {len(ds)} | {len(set(ds))} | {held} |")
    out += ["", "## Largest reductions by dimension", "",
            "From the first to the last recorded upper bound **within the race**. "
            "This avoids attributing decades of missing intermediate steps to a single contributor. "
            "Includes all applicable decreases.", "",
            "| Dimension | Reduction |", "|--:|--:|"]
    out.extend(f"| [{d}D](#{d}d) | {display(p)} |" for p, d in ranking[:10])
    out += ["", *index(a, scope)]
    raw = io.StringIO()
    w = csv.writer(raw, lineterminator="\n")
    w.writerow(["dimension", "step", "date_or_witness_msk", "applies_to", "source_scope",
                "kind", "credit", "method", "previous_upper", "upper", "occupied_upper",
                "reduction_percent_approx", "source"])
    bootstrap = data("cohn_bootstrap_baseline_20261117/gap_history1_96.json")
    for d, steps in a.items():
        out += heading(d)
        if d >= 9 and d != 24 and scope == upper.ALL:
            sample = max(bootstrap[str(d)], key=lambda row: row["N"])
            estimate = density(d, (Q(sample["gap"])/2)**d)
            out += [f"[2020 numerical LP estimate](METHODS.md#numerical-comparisons) ≈ {estimate} "
                    f"at N = {sample['N']}. Excluded from the record chain.", ""]
        out += ["| Date | Occupied upper | Reduction | Contributor | Source |",
                             "|:--|--:|--:|:--|:--|"]
        prev = None
        for i, e in enumerate(steps):
            change = reduction(e.q, prev) if prev else None
            value = decimal(e.q)
            w.writerow([d, i, e.when, scope, e.scope, e.kind, e.credit, e.method,
                        prev, e.q, value, decimal(change, 12) if change else "", e.source])
            label = e.when[:10] or "Start"
            if study := upper.december_study(e):
                label += f" [study {upper.DEC30.index(study)+1}](../research/{study}/)"
            if e.kind in ("reported", "optimum", "derived") and e.when >= START:
                label = "Documented "+label
            method = e.method
            if e.kind == "project":
                method = re.sub(r"_?2026[0-9]{4}$", "", method.split("/")[-1]).replace("_", " ")
                if re.fullmatch(r"dim[0-9]+", method):
                    method = f"{d}D certificate"
                method = method[0].upper() + method[1:]
            if e.scope != scope and i:
                method += " (general)"
            if e.kind == "table":
                value = "≈"+value
            delta = display(change) if change else "—"
            out.append(f"| {label} | {value} | {delta} | {e.credit or 'Elementary'} | {source_link(method, e.source)} |")
            prev = e.q
    return {name.upper()+".md": "\n".join(out)+"\n", name+".csv": raw.getvalue()}


def outputs(lower):
    a = lattice.replay()
    releases = lattice.check_tables(a)
    _, high = lattice.bounds()
    totals, ranking = scoreboard(a, high)
    general, restricted = upper.replay()
    upper.verify(general, restricted, lower, a)
    files = {"LATTICE-LOWER.md": lower_page(a, high, totals, ranking),
             "lattice-lower.csv": export(a, high),
             "lattice-lower.svg": chart.draw(a, high, totals, ranking, lattice=True),
             "upper-bounds.svg": chart.ceilings(general, restricted)}
    files.update(upper_page(restricted, upper.LAT, "lattice-upper"))
    files.update(upper_page(general, upper.ALL, "upper"))
    files.update(overview.outputs(lower, general, a, restricted))
    print(f"Checked {releases} lattice lower releases and both upper series in 1–96D.")
    return files
