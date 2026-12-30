"""Generate navigation from the reviewed catalog and published record tables."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import re
import subprocess
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
ROLES = {
    "Current": "Supplies a result used in the current tables, or a construction matching a current bound.",
    "Superseded": "Earlier result or search behind a bound that has since improved.",
    "Negative result": "An obstruction, exclusion or ceiling for a specified family. The hypotheses in the linked study determine its scope.",
    "Exploratory": "Search, construction, or mixed study. Check the linked evidence for the scope of each claim.",
    "Reference": "Background data, comparisons, corrections or source audits.",
}


def tracked():
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode()
    return set(names.split("\0")) - {""}


def read(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def dimensions(value):
    if value == "Various":
        return set()
    result = set()
    for part in value.split():
        first, _, last = part.partition("-")
        a, b = int(first), int(last or first)
        if not 1 <= a <= b <= 96:
            raise ValueError(f"Bad dimension range {part}")
        result.update(range(a, b + 1))
    if not result:
        raise ValueError("Supply the primary dimensions or Various")
    return result


def display(dims):
    runs = []
    for n in sorted(dims):
        if runs and runs[-1][1] == n - 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in runs) or "Various"


def catalog(files):
    folders = {f.split("/")[1] for f in files if f.startswith("research/") and f.count("/") >= 2}
    entries = read("research/catalog.csv")
    listed = {r["directory"] for r in entries}
    if folders != listed or len(entries) != len(listed):
        raise ValueError(f"Check duplicate or missing research rows. Unlisted {folders-listed}, removed {listed-folders}")
    by_dim = defaultdict(list)
    by_method = defaultdict(list)
    by_role = defaultdict(list)
    current = sources()
    for item in entries:
        name = item["directory"]
        entry = item["entry"]
        if entry != "." and f"research/{name}/{entry}" not in files:
            raise ValueError(f"Missing entry point in {name}")
        dims = dimensions(item["dimensions"])
        role = item["role"]
        if name in current:
            dims.update(current[name])
            if role != "Reference":
                role = "Current"
        if role not in ROLES or not item["subject"].strip() or not item["method"].strip():
            raise ValueError(f"Incomplete catalog row for {name}")
        item.update(scope=display(dims), status=role, dims=dims)
        by_method[item["method"]].append(item)

    intro = ["# Research catalog", "",
             "[Current bounds](../BOUNDS.md) · [Selected studies](README.md) · "
             "[By status](#by-status) · [By dimension](#by-dimension) · [Source data](catalog.csv)", "",
             f"All **{len(entries)} research directories** are included. Each study has one primary method. "
             "The dimension index covers the principal targets. Broad surveys and cross-dimensional "
             "searches also appear under *Various*. A study can contain both positive and negative results. "
             "Use the dated histories to check individual claims.", "",
             "## By method", ""]
    body = []
    for i, method in enumerate(sorted(by_method), 1):
        group = by_method[method]
        intro.append(f"- [{method}](#method-{i}) ({len(group)})")
        body += ["", f'<a id="method-{i}"></a>', "", f"## {method}", "",
                 "| ID | Dimensions | Study | Status |", "|:--|:--|:--|:--|"]
        group.sort(key=lambda x: (min(x["dims"], default=100), x["directory"]))
        for j, r in enumerate(group, 1):
            tag = f"{i}.{j:02}"
            anchor = f"study-{i}-{j}"
            ref = f"[{tag}](#{anchor})"
            by_role[r["status"]].append(ref)
            for d in r["dims"] or {0}:
                by_dim[d].append(ref)
            link = quote(r["directory"]) + "/"
            if r["entry"] != ".":
                link += quote(r["entry"])
            title = r["subject"].replace("|", "&#124;")
            body.append(f'| <a id="{anchor}"></a>{tag} | {r["scope"]} | [{title}]({link}) | {r["status"]} |')
        body += ["", "[Methods](#by-method) · [Dimensions](#by-dimension) · [Status](#by-status)"]
    intro += ["", "## By status", "", "Select an ID to see the study and its evidence. IDs apply to this edition.", ""]
    for role, definition in ROLES.items():
        refs = by_role[role]
        if refs:
            intro += [f"**{role} ({len(refs)})** — {definition}", "", " ".join(refs), ""]
    index = ["", "## By dimension", "", "The first number of each ID identifies the method above. "
             "Open the lower or upper history for either packing class.", "",
             "| Dimension | General | Lattice | Study IDs |", "|--:|:--|:--|:--|"]
    for d in sorted(by_dim):
        label, general, lattice = "Various", "—", "—"
        if d:
            label = f"{d}D"
            start = 1 + 24 * ((d - 1) // 24)
            general = (f"[Lower](../records/{start}-{start+23}.md#{d}d) · "
                       f"[Upper](../records/UPPER.md#{d}d)")
            lattice = (f"[Lower](../records/LATTICE-LOWER.md#{d}d) · "
                       f"[Upper](../records/LATTICE-UPPER.md#{d}d)")
        index.append(f'| {label} | {general} | {lattice} | {" ".join(by_dim[d])} |')
    return "\n".join(intro + body + index) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh generated pages")
    args = parser.parse_args()
    files = tracked()
    outputs = {"research/CATALOG.md": catalog(files)}
    for name, result in outputs.items():
        path = ROOT / name
        if args.write:
            path.write_bytes(result.encode())
        if not path.exists() or path.read_bytes() != result.encode():
            raise SystemExit(f"Stale {name}. Run python tools/catalog.py --write")
        print(f"Checked {name}")


def sources():
    active = defaultdict(set)
    for table in ("chronology", "upper", "lattice-lower", "lattice-upper"):
        latest = {int(r["dimension"]): r for r in read(f"records/{table}.csv")}
        for d, row in latest.items():
            match = re.search(r"research/([^/]+)/", row["source"])
            if match:
                active[match[1]].add(d)
    return active


if __name__ == "__main__":
    main()
