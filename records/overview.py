"""Build the four project comparisons and the separate full density catalog."""

from dataclasses import dataclass
from datetime import date
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from posixpath import normpath

from build import path
from history import DIMS, END, Q, ROOT, START, Step, density, gain, opening_bounds
import lattice
import upper
from project_chart import draw

BEGIN = "<!-- density-overview:start -->"
END_MARK = "<!-- density-overview:end -->"
PROJECT = "Alexey Kravatskiy"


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
           "Above 48D the last external bounds in the archive before our work date to 1958 or 1979. "
           "Those percentages span a long gap in the historical record. The chart ranks 4–48D only. "
           "[Numerical estimates from 2020](NUMERICAL_BENCHMARKS49_96.md) are excluded. "
           "Urban subsequently improved all 48 of our 49–96D bounds."),
    Series("lattice-lower", "Lattice-only lower bounds", "LATTICE-LOWER.md", 30,
           "Each comparison uses lattices on both sides. For instance, the earlier 29D lattice "
           "was Bacher’s, while Vardy’s packing sets the general comparison."),
    Series("lattice-upper", "Lattice-only upper bounds", "LATTICE-UPPER.md", 23,
           "The ten [joint class certificates](research/cyclic_lattice_20261229/joint_classes/) "
           "replace the earlier cyclic results in 13–15D and 17–23D. "
           "Only improvements proved specifically for lattices receive project credit here."),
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


def dec(q):
    return Decimal(q.numerator) / q.denominator


def citation(old, archive):
    if old.kind == "product":
        # Credit the source for the large factor, not for our later product.
        factor = int(old.key.split("+")[0])
        parent = next(e for e in reversed(archive[factor]) if e.when <= old.when)
        return f"{parent.credit} · {old.method}", parent.source
    author = {
        "gsec": "Gabriele Nebe · Γ₇₂ section",
        "bcssec": "Bos, Conway & Sloane · BCS88 section",
        "qsec": f"Quebbemann · Q{old.d}",
        "kl": "Shioda / Cohn–Zhao",
        "rogers": "Shioda / Rogers",
        "repair": "Leterrier · repaired lamination",
    }.get(getattr(old, "key", None), old.credit.removesuffix(" inputs"))
    return author, old.source


def comparisons(spec, archive, lower):
    high = None
    if spec.higher:
        _, high = lattice.bounds() if spec.scope == upper.LAT else opening_bounds()
    result = {}
    for d, steps in archive.items():
        ours = [i for i, e in enumerate(steps) if e.credit == PROJECT and e.when >= START
                and (e.kind == "race" if spec.higher else e.scope == spec.scope)]
        if not ours:
            continue
        i = ours[-1]
        new = steps[i]
        # Never charge an intermediate project result as an external predecessor.
        old = next(e for e in reversed(steps[:i]) if e.credit != PROJECT)
        if spec.higher:
            denominator = max(old.q, high[d])
            pct = gain(new.q/denominator)
            gap = floor = None
        else:
            denominator = old.q
            pct = dec(100 * (old.q-new.q) / old.q)
            floor = Q(density(d, lower[d][-1].q))
            gap = dec(100 * (old.q-new.q) / (old.q-floor))
            assert 0 < gap <= 100
        assert pct > 0
        result[d] = Comparison(old, new, steps[-1], denominator, pct, gap, floor, *citation(old, archive))
    return result


def target(source):
    return source if source.startswith("https://") else normpath("records/"+source)


def stamp(e):
    if e.when < START:
        label = e.when[:4]
    else:
        label = date.fromisoformat(e.when[:10]).strftime("%d %b %Y").lstrip("0")
    if e.kind in ("product", "derived"):
        return f"{label} inputs"
    if e.kind in ("reported", "witness") or (e.kind == "optimum" and e.when >= START):
        return f"by {label}"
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
    while digits < 18 and value(old, digits) == value(new, digits):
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
    label = f"{method} · {row.author}" if method else row.author
    previous = f"{prior}<br>[{label}]({target(row.source)}) · {stamp(old)}"
    project = f"**{value(new, digits)}**<br>[{new.method}]({target(new.source)}) · {stamp(new)}"
    if last != new:
        project += f"<br>Later · [{last.credit}]({target(last.source)}) · {stamp(last)} · {value(last, digits)}"
    dimension = f"[{d}]({spec.link(d)})"
    if row.floor is not None:
        lower_page = path(d) if spec.scope == upper.ALL else "LATTICE-LOWER.md"
        dimension += f"<br>[{number(row.floor, 5, ROUND_FLOOR)}](records/{lower_page}#{d}d)"
    cells = [dimension, previous, project, f"**{percent(row.percent)}**"]
    if row.gap is not None:
        cells.append(percent(row.gap))
    return "| " + " | ".join(cells) + " |"


def section(spec, archive, rows):
    name = spec.name
    labels = {"general-lower": ["packing-constructions-lower-bounds", "packing-11d"],
              "general-upper": ["registered-results"],
              "lattice-lower": ["lattice-only-lower-bounds-in-1d96d"]}
    out = [f'<a id="{anchor}"></a>' for anchor in labels.get(name, [])]
    held = sum(r.latest == r.result for r in rows.values())
    count = sum(e.credit == PROJECT and e.when >= START and
                (e.kind == "race" if spec.higher else e.scope == spec.scope)
                for steps in archive.values() for e in steps)
    csv = {"general-lower": "chronology", "general-upper": "upper"}.get(name, name)
    out.extend(["", f"## {spec.title}", "",
                f"**{count} project improvements in {len(rows)} dimensions** · "
                f"{held} still leading · [Contributors](records/{spec.page}#contributors) · "
                f"[Full history](records/{spec.page}#by-dimension) · [CSV](records/{csv}.csv)", "",
                spec.notes, "",
                f"[![{spec.title} by dimension and largest percentage changes]"
                f"(records/{name}-comparison.svg)](records/{name}-comparison.svg)", ""])
    if spec.higher:
        out += ["| n | Previous lower bound | Our lower bound | Increase |", "|--:|:--|:--|--:|"]
    else:
        out += ["| n / lower | Previous upper bound | Our upper bound | Reduction | Gap closed |",
                "|--:|:--|:--|--:|--:|"]
    out.extend(table_row(spec, d, r) for d, r in rows.items())
    out.extend(["", "[Back to top](#sphere-packing-density-bounds-and-constructions) · "
                "[All four bounds by dimension](BOUNDS.md)", ""])
    return "\n".join(out).strip()


def catalog(archives):
    out = ["# Sphere packing bounds by dimension", "",
           "[Project comparisons](README.md) · [Evidence and dates](records/METHODS.md)", "",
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
        files[f"{spec.name}-comparison.svg"] = draw(spec, a, rows)
    files["../README.md"] = before + "\n\n".join([BEGIN, *sections, END_MARK]) + after
    return files
