"""Build the four project comparisons and the separate full density catalog."""

from collections import defaultdict
import csv
from io import StringIO
from dataclasses import dataclass
from datetime import date
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from posixpath import normpath

from build import path
from references import source_link
from history import (DIMS, END, PROJECT, Q, ROOT, START, Step, V2, contributor,
                     data, density, gain, literature, opening_bounds)
import lattice
import upper
from project_chart import draw

BEGIN = "<!-- density-overview:start -->"
END_MARK = "<!-- density-overview:end -->"
INHERITED_PROJECT = "This project (general)"


@dataclass(frozen=True)
class Series:
    name: str
    title: str
    page: str
    focus: int
    notes: str

    @property
    def higher(self):
        return self.name.endswith("lower")

    @property
    def scope(self):
        return upper.LAT if self.name.startswith("lattice") else upper.ALL

    def link(self, d):
        page = path(d) if self.name == "general-lower" else self.page
        return f"records/{page}#{d}d"


SERIES = (
    Series("general-lower", "General lower bounds", "README.md", 29,
           "In 11D, Henry Cohn later improved our packing. In 26D, "
           "[Mario Kummer](records/25-48.md#26d) holds the latest bound. "
           "Our 30D lattice matched Vardy’s general record and counts only in the lattice table."),
    Series("general-upper", "General upper bounds", "UPPER.md", 16,
           "**37–96D (†)** start with Rogers (1958) or Levenshtein (1979). "
           "Shares include the first recorded drop from that bound and may overstate our contribution "
           "if intermediate results are missing. The chart ranks gains and shows shares for 4–36D. "
           "[Numerical estimates from 2020](NUMERICAL_BENCHMARKS49_96.md) stay outside the record chain. "
           "Urban subsequently improved all 48 of our 49–96D bounds."),
    Series("lattice-lower", "Lattice-only lower bounds", "LATTICE-LOWER.md", 30,
           "Each comparison uses lattices on both sides. For instance, the earlier 29D lattice "
           "was Bacher’s, while Vardy’s packing sets the general comparison."),
    Series("lattice-upper", "Lattice-only upper bounds", "LATTICE-UPPER.md", 23,
           "The ten [joint class certificates](research/cyclic_lattice_20261229/joint_classes/) "
           "replace the earlier cyclic results in 13–15D and 17–23D. "
           "Only lattice-specific advances enter the rankings.\n\n"
           "**49–96D** show how much general results lowered the lattice bound. "
           "Shares marked *general* use the lattice history, starting with "
           "[Zubrilina v1](https://arxiv.org/pdf/2610.35830v1#page=7) in 32 dimensions. "
           "In the other 16 (†), the first recorded drop spans decades and may include missing steps. "
           "The stronger [50D research certificate](research/lattice50_independent_20261117/) "
           "is listed separately from the registered bounds."),
)


@dataclass(frozen=True)
class Comparison:
    previous: Step | upper.Bound
    result: Step | upper.Bound
    latest: Step | upper.Bound
    prior_high: Q
    percent: Decimal
    gap: Decimal | None
    floor: Q | None
    author: str
    source: str
    external: Step | upper.Bound | None
    amounts: dict[str, Decimal]
    shares: dict[str, Decimal]

    @property
    def classical_start(self):
        return isinstance(self.previous, upper.Bound) and self.previous.when in {"1958", "1979"}


def dec(q):
    return Decimal(q.numerator) / q.denominator


def citation(old, archive):
    if old.kind == "product":
        # Credit the source for the large factor, not for our later product.
        factor = int(old.key.split("+")[0])
        parent = next(e for e in reversed(archive[factor]) if e.when <= old.when)
        return f"{parent.credit}, {old.method}", parent.source
    author = {
        "gsec": "Gabriele Nebe, Γ₇₂ section",
        "bcssec": "Bos, Conway & Sloane, BCS88 section",
        "qsec": f"Quebbemann, Q{old.d}",
        "kl": "Shioda / Cohn–Zhao",
        "rogers": "Shioda / Rogers",
        "repair": "Leterrier, repaired lamination",
    }.get(getattr(old, "key", None), old.credit.removesuffix(" inputs"))
    return author, old.source


def is_project(spec, e):
    return e.credit == PROJECT and e.when >= START and (
        e.kind == "race" if spec.higher else e.scope == spec.scope)


def contributions(spec, chain, start):
    """Add changes in occupied fraction, never percentages or squared densities."""
    amounts = defaultdict(Decimal)
    before = start
    for e in chain:
        who = contributor(e.credit)
        if spec.higher:
            # Rationalize the difference of the two square roots.
            delta = dec((e.q - before) * V2[e.d]) / (
                dec(e.q * V2[e.d]).sqrt() + dec(before * V2[e.d]).sqrt())
        else:
            delta = dec(before - e.q)
            if e.scope != spec.scope:
                who += " (general)"
        assert delta > 0
        amounts[who] += delta
        before = e.q
    total = sum(amounts.values())
    shares = {who: 100 * q / total for who, q in amounts.items()}
    assert abs(sum(shares.values())-100) < Decimal("1e-50")
    return dict(amounts), shares


def comparisons(spec, archive, lower):
    high = None
    alternatives = defaultdict(list)
    if spec.higher:
        _, high = lattice.bounds() if spec.scope == upper.LAT else opening_bounds()
        for e in lattice.lattice_sources() if spec.scope == upper.LAT else literature():
            if e.kind in ("published", "witness"):
                alternatives[e.d].append(e)
    else:
        # Keep outside certificates even if their release missed the record.
        for e in upper.reports():
            if e.credit != PROJECT and e.scope in (upper.ALL, spec.scope):
                alternatives[e.d].append(e)
    result = {}
    for d, steps in archive.items():
        ours = [i for i, e in enumerate(steps) if is_project(spec, e)]
        if not ours and spec.name == "lattice-upper" and d >= 49:
            # Use only unrestricted steps that actually lowered the lattice ceiling.
            ours = [i for i, e in enumerate(steps) if e.credit == PROJECT and
                    e.when >= START and e.scope == upper.ALL]
        if not ours:
            continue
        first = ours[0]
        old, new = steps[first-1], steps[ours[-1]]
        # A product or section inferred here is not a separate outside submission.
        choices = [e for e in steps if e.credit != PROJECT and
                   e.kind not in {"derived", "product", "start", "formula"}]
        external = (max if spec.higher else min)(choices + alternatives[d],
                                                key=lambda e: e.q, default=None)
        start = max(old.q, high[d]) if spec.higher else old.q
        gap = floor = None
        with localcontext() as ctx:
            ctx.prec = 70
            if spec.higher:
                pct = gain(new.q/start)
            else:
                floor = Q(density(d, lower[d][-1].q))
                pct = dec(100 * (start-new.q) / start)
                gap = dec(100 * (start-new.q) / (start-floor))
                assert 0 < gap <= 100
            assert pct > 0
            # Even an inherited certificate can lower the lattice ceiling.
            # Replay that chain from its own baseline and keep the scope in the credit.
            amounts, shares = contributions(spec, steps[first:], start)
        result[d] = Comparison(old, new, steps[-1], start, pct, gap, floor,
                               *citation(old, archive), external, amounts, shares)
    return result


def participation(spec, rows):
    raw = StringIO()
    writer = csv.writer(raw, lineterminator="\n")
    writer.writerow(["dimension", "first_comparison", "project_best", "external_best",
                     "latest", "project_gain_percent", "gap_closed_percent",
                     "contributor", "density_change_magnitude", "share_percent", "basis"])
    for d, r in rows.items():
        previous = value(r.previous, 18)
        basis = "historical gap" if r.classical_start else "archived"
        if r.prior_high != r.previous.q:
            previous = number(Q(density(d, r.prior_high)), 18, ROUND_CEILING)
            basis = "high endpoint"
        common = [d, previous, value(r.result, 18), value(r.external, 18) if r.external else "",
                  value(r.latest, 18), r.percent, r.gap]
        if not is_project(spec, r.result):
            basis = "inherited general bound, " + basis
        for who, amount in r.amounts.items():
            writer.writerow([*common, who, f"{amount:.16g}", f"{r.shares[who]:.16g}", basis])
    return raw.getvalue()


def target(source):
    return source if source.startswith("https://") else normpath("records/"+source)


def stamp(e):
    if len(e.when) == 7:
        label = date.fromisoformat(e.when+"-01").strftime("%b %Y")
    elif len(e.when) < 10:
        label = e.when[:4]
    else:
        label = date.fromisoformat(e.when[:10]).strftime("%d %b %Y").lstrip("0")
    if e.kind in ("product", "derived"):
        return f"{label} inputs"
    if "arxiv.org/" in e.source:
        return label
    if e.kind == "witness":
        if e.key == "let":
            return "1999 table, 2022 construction"
        role = {"e60": "Communication", "old": "Third edition",
                "elkies": "Catalogue reference", "bos": "Preprint cited"}.get(e.key, "Documented")
        return f"{role} {label}"
    return label


def number(q, digits, rounding):
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = rounding
        x = dec(q)
        if x < Decimal("0.0001"):
            return f"{x:.{digits-1}e}"
        return str(x)


def value(e, digits):
    if isinstance(e, Step):
        return number(Q(density(e.d, e.q)), digits, ROUND_FLOOR)
    return number(e.q, digits, ROUND_CEILING)


def percent(p):
    if p < Decimal("0.0001"):
        return f"{p:.4e}%"
    return f"{p:,.6f}".rstrip("0").rstrip(".")+"%"


def table_row(spec, d, row):
    old, new, last = row.previous, row.result, row.latest
    # Keep additional digits where ordinary table precision would hide a change.
    digits = 12
    ext = row.external
    while digits < 18 and any(e and e.q != new.q and value(e, digits) == value(new, digits)
                              for e in (old, ext)):
        digits += 1
    prior = value(old, digits)
    if row.prior_high != old.q:
        end = Q(density(d, row.prior_high))
        prior = f"[{prior}, {number(end, digits, ROUND_CEILING)}]"
    method = {
        "codes": "P₁₁a", "leech64": "Λ₁₄", "vardy": "B₂₉*", "bacher": "B₂₉",
        "elkies": f"Q{d}", "bos": "Construction C", "barnes83": "Construction D",
        "kp": "KP₃₆", "old": f"D{d}", "mw": f"MW{d}", "mw64": "MW₆₄",
        "ne64": "Ne₆₄", "bcs": "BCS96", "bn": "L₈₀ section",
    }.get(getattr(old, "key", None))
    label = f"{row.author}, {method}" if method else contributor(row.author)
    if label == "V. I. Levenshtein":
        label += " via Cohn & Elkies"
    if old.credit == PROJECT:
        label += " (general)"
    previous = f"{prior}<br>{source_link(label, target(row.source))}<br>{stamp(old)}"
    if row.classical_start:
        previous += "†"

    def best(e):
        v = value(e, digits)
        return f"**{v}**" if e.q == last.q else v

    inherited = not is_project(spec, new)
    method = new.method + " (general)" if inherited else new.method
    project = f"{best(new)}<br>[{method}]({target(new.source)})<br>{stamp(new)}"
    if inherited and d == 50:
        # Preserve the audit's research-only status and its strict safe endpoint.
        audit = data("lattice50_independent_20261117/exact_result.json")
        bound = Q(audit["safe_upper"])
        assert audit["status"] == "PASS" and audit["dimension"] == d and bound < last.q
        project += (f"<br>[&lt;{number(bound, 9, ROUND_CEILING)} (research only)]"
                    "(research/lattice50_independent_20261117/AUDIT.md)<br>17 Nov 2026")
    if ext is None:
        external = "—"
    elif ext == old:
        external = previous
    else:
        external = f"{best(ext)}<br>{source_link(ext.credit, target(ext.source))}<br>{stamp(ext)}"
    dimension = f"[{d}]({spec.link(d)})"
    if row.floor is not None:
        lower_page = path(d) if spec.scope == upper.ALL else "LATTICE-LOWER.md"
        dimension += f"<br>[{number(row.floor, 5, ROUND_FLOOR)}](records/{lower_page}#{d}d)"
    share = (percent(row.shares[INHERITED_PROJECT]) + "<br>general" if inherited
             else percent(row.shares["This project"]))
    cells = [dimension, previous, project, external, percent(row.percent), share]
    if not spec.higher:
        cells.append(percent(row.gap))
    return "| " + " | ".join(cells) + " |"


def breakdown(spec, rows):
    """Show every credited decrease or increase, including subpixel bar segments."""
    mixed = [(d, r) for d, r in rows.items() if len(r.amounts) > 1]
    if not mixed:
        return []
    change = "Increase" if spec.higher else "Decrease"
    out = ["", f'<a id="{spec.name}-shares"></a>', "", "<details>",
           "<summary>Show contributions by dimension</summary>", "",
           "These dimensions have at least two contributors. Shares count strict changes from the starting record. "
           "Select a dimension to see the individual steps.", "",
           f"| Dimension | Contributor or team | {change} in Δ | Share |", "|--:|:--|--:|--:|"]
    for d, row in mixed:
        link = f"**[{d}D]({spec.link(d)})**" + ("†" if row.classical_start else "")
        for who in sorted(row.shares, key=row.shares.get, reverse=True):
            p = row.shares[who]
            share = f"{p:.10f}%" if p > Decimal("99.999999") else percent(p)
            out.append(f"| {link} | {who} | {row.amounts[who]:.7g} | {share} |")
            link = ""
    return [*out, "", "</details>"]


def section(spec, archive, rows):
    name = spec.name
    labels = {"general-lower": ["packing-constructions-lower-bounds", "packing-11d"],
              "general-upper": ["registered-results"],
              "lattice-lower": ["lattice-only-lower-bounds-in-1d96d"]}
    out = [f'<a id="{anchor}"></a>' for anchor in labels.get(name, [])]
    direct = [r for r in rows.values() if is_project(spec, r.result)]
    held = sum(r.latest.q == r.result.q for r in direct)
    count = sum(is_project(spec, e)
                for steps in archive.values() for e in steps)
    csv = {"general-lower": "chronology", "general-upper": "upper"}.get(name, name)
    details = breakdown(spec, rows)
    shares_link = f"[Shares by dimension](#{name}-shares) &emsp; " if details else ""
    out.extend(["", f"## {spec.title}", "",
                f"**{count} project improvements in {len(direct)} dimensions** "
                f"({held} still leading)", "",
                f"[Contributors](records/{spec.page}#contributors) &emsp; "
                f"[Full history](records/{spec.page}#by-dimension) &emsp; [CSV](records/{csv}.csv) &emsp; "
                f"{shares_link}[Shares CSV](records/{name}-shares.csv)", "",
                spec.notes, "",
                f"[![{spec.title} by dimension and largest percentage changes]"
                f"(records/{name}-comparison.svg)](records/{name}-comparison.svg)", ""])
    cols = ["n" if spec.higher else "n / lower", "Starting record", "This project",
            "Best external", "Gain", "Project share"]
    if not spec.higher:
        cols.append("Gap closed")
    out += ["| " + " | ".join(cols) + " |", "|--:|:--|:--|:--|" + "--:|"*(len(cols)-4)]
    out.extend(table_row(spec, d, r) for d, r in rows.items())
    out.extend(details)
    out.extend(["", "[Back to top](#sphere-packing-density-bounds-and-constructions) &emsp; "
                "[All four bounds by dimension](BOUNDS.md)", ""])
    return "\n".join(out).strip()


def catalog(archives):
    out = ["# Sphere packing bounds by dimension", "",
           "[Project comparisons](README.md) &emsp; [Evidence and dates](records/METHODS.md)", "",
           f"Latest archived values through {date.fromisoformat(END):%d %B %Y}. "
           "Select any value for its history. **Bold pairs** show an optimum as a truncated "
           "decimal. Elsewhere lower bounds round down and upper bounds round up.", "",
           "| n | General lower | General upper | Lattice lower | Lattice upper |",
           "|--:|--:|--:|--:|--:|"]
    for d in DIMS:
        cells = []
        for spec, archive in zip(SERIES, archives, strict=True):
            lower, higher = archives[0:2] if spec.scope == upper.ALL else archives[2:4]
            top = higher[d][-1]
            if d == 1 or top.kind == "optimum":
                label = "**"+value(lower[d][-1], 9)+"**"
            else:
                label = value(archive[d][-1], 9)
            cells.append(f"[{label}]({spec.link(d)})")
        out.append(f"| {d} | " + " | ".join(cells) + " |")
    return "\n".join(out)+"\n"


def outputs(*archives):
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert text.count(BEGIN) == text.count(END_MARK) == 1
    before, remaining = text.split(BEGIN)
    _, after = remaining.split(END_MARK)
    files = {"../BOUNDS.md": catalog(archives)}
    sections = []
    for spec, a in zip(SERIES, archives, strict=True):
        rows = comparisons(spec, a, archives[0] if spec.scope == upper.ALL else archives[2])
        sections.append(section(spec, a, rows))
        files[f"{spec.name}-shares.csv"] = participation(spec, rows)
        ranked = {d: r for d, r in rows.items() if is_project(spec, r.result)}
        files[f"{spec.name}-comparison.svg"] = draw(spec, a, ranked)
    files["../README.md"] = before + "\n\n".join([BEGIN, *sections, END_MARK]) + after
    return files
