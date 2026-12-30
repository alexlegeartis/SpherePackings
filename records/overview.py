"""The main README figure, summary and dimension tables share one archive snapshot."""

from collections import Counter
from datetime import date
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from html import escape
from math import log10

from build import path
from chart import GRID, INK, LINE, RED, SLATE, TEAL
from history import DIMS, END, Q, START, ROOT, V2, density, gain

BEGIN = "<!-- density-overview:start -->"
END_MARK = "<!-- density-overview:end -->"
PROJECT = "Alexey Kravatskiy"


def chart(lower, upper, lattice_lower, lattice_upper):
    # All four curves use occupied fraction. In the lower panel, divide by
    # the weaker bound for each comparison, so the percentages are positive.
    levels = [[None] + [a[d][-1].q for d in DIMS]
              for a in (lower, upper, lattice_lower, lattice_upper)]
    lo, hi, ll, lu = levels
    gains = {d: float(gain(lo[d] / ll[d])) for d in DIMS}
    cuts = {d: float(100 * (1 - lu[d] / hi[d])) for d in DIMS}
    assert min(cuts.values()) >= 0
    stamp = date.fromisoformat(END).strftime("%d %B %Y")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="912" '
        'viewBox="0 0 1440 912" role="img" aria-labelledby="title description">',
        '<title id="title">Sphere packing density bounds in dimensions 1–96</title>',
        f'<desc id="description">All packings and lattices through {stamp}. '
        'The log plot shows lower and upper bounds. The bars show the relative '
        'differences between classes. Values and evidence are linked in the README.</desc>',
        '<rect width="1440" height="912" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    def text(x, y, label, size=21, color=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{color}" text-anchor="{anchor}" '
                   f'font-size="{size}"{weight}>{escape(str(label))}</text>')

    def line(x1, y1, x2, y2, color=LINE, width=1, dash=False):
        rule = ' stroke-dasharray="4 5"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{color}" '
                   f'stroke-width="{width}"{rule}/>')

    def mark(x, y, color, lattice):
        if lattice:
            svg.append(f'<path d="M{x:.1f} {y-5:.1f}l5 5 -5 5 -5 -5Z" fill="white" '
                       f'stroke="{color}" stroke-width="2.2"/>')
        else:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.7" fill="{color}"/>')

    def x(d):
        return 101 + (d-1)*13.45

    def y(i, d):
        value = levels[i][d]
        exponent = log10(value*V2[d])/2 if i in (0, 2) else log10(value)
        return 136 - 19*exponent

    text(43, 52, "Sphere packing density in dimensions 1–96", 40, bold=True)
    text(1395, 50, stamp, 24, SLATE, "end")
    line(43, 73, 1395, 73, INK, 1.6)
    text(43, 109, "Occupied fraction Δ   ·   log scale", 23, bold=True)
    colors = [TEAL, RED, TEAL, RED]
    for i, (left, label) in enumerate([(516, "General lower"), (731, "General upper"),
                                       (948, "Lattice lower"), (1162, "Lattice upper")]):
        line(left-15, 101, left+15, 101, colors[i], 2.5, i >= 2)
        mark(left, 101, colors[i], i >= 2)
        text(left+23, 109, label, 22, colors[i], bold=True)

    def points(i, dims):
        return " ".join(f"{x(d):.1f},{y(i, d):.1f}" for d in dims)

    svg.append(f'<polygon points="{points(0, DIMS)} {points(1, reversed(DIMS))}" fill="#eff3f7"/>')
    for k in range(0, 23, 2):
        pos = 136 + 19*k
        tick = "10⁻"+str(k).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
        text(80, pos+7, tick if k else "1", 19, SLATE, "end")
        line(92, pos, 1390, pos, GRID, dash=True)
    for d in range(8, 97, 8):
        line(x(d), 136, x(d), 554, GRID, dash=True)
    for i, color in enumerate(colors):
        style = 'stroke-width="1.5" stroke-dasharray="4 5"' if i >= 2 else 'stroke-width="2.7"'
        svg.append(f'<polyline points="{points(i, DIMS)}" fill="none" stroke="{color}" {style}/>')
        for d in DIMS:
            if i < 2 or levels[i][d] != levels[i-2][d]:
                mark(x(d), y(i, d), color, i >= 2)

    for d in DIMS:
        if d == 1 or upper[d][-1].kind == "optimum":
            mark(x(d), y(0, d), INK, False)
    for i, d, label, dx, dy in [(0, 8, "8D · E₈", -12, 57), (0, 24, "24D · Leech", 12, 63),
                               (0, 48, "48D", -34, 57), (0, 72, "72D · Γ₇₂", -35, 57),
                               (1, 96, "96D upper", -59, -39), (0, 96, "96D lower", -145, 15)]:
        a, b = x(d)+dx, y(i, d)+dy
        if d == 96 and not i:
            line(x(d)-7, y(i, d)+4, a+59, b-6)
        else:
            line(x(d), y(i, d)+(8 if dy > 0 else -8), a, b+(-21 if dy > 0 else 8))
        text(a, b, label, 20, colors[i], "middle", True)

    svg.append('<rect x="890" y="130" width="510" height="139" fill="white"/>')
    text(902, 166, "Matching lower and upper bounds", 25, bold=True)
    line(902, 180, 1380, 180, INK)
    for i, (label, a) in enumerate([("All packings", upper), ("Lattices", lattice_upper)]):
        dims = [d for d in DIMS if d == 1 or a[d][-1].kind == "optimum"]
        end = next(d-1 for d in DIMS if d not in dims)
        ranges = [f"1–{end}", *(str(d) for d in dims if d > end)]
        text(902, 209+36*i, label, 22, SLATE)
        text(1379, 209+36*i, ", ".join(ranges), 23, INK, "end", True)
    line(902, 258, 1380, 258)
    svg.append('<rect x="104" y="428" width="495" height="110" fill="white"/>')
    text(122, 451, "Reading the curves", 24, bold=True)
    text(122, 478, "Shading spans the general bounds.", 21, SLATE)
    text(122, 504, "Diamonds mark differences for lattices.", 21, SLATE)
    text(122, 530, "Navy dots mark exact general optima.", 21, SLATE)

    line(92, 566, 1390, 566, INK)
    for d in (1, *range(4, 97, 4)):
        text(x(d), 592, d, 19, INK, "middle")
    text(43, 636, "Difference between packing classes", 27, bold=True)
    text(525, 635, "↑  General lower vs. lattice lower", 21, TEAL, bold=True)
    text(968, 635, "↓  Lattice upper vs. general upper", 21, RED, bold=True)
    base = 764
    scale = min(1.35, 103/max(gains.values()), 61/max(cuts.values()))
    for tick in (60, 30, 0, -30):
        pos = base - scale*tick
        text(80, pos+6, f"{abs(tick)}%", 18, SLATE, "end")
        line(92, pos, 1390, pos, INK if not tick else GRID, dash=bool(tick))
    for sign, data, color in [(1, gains, TEAL), (-1, cuts, RED)]:
        for d, p in data.items():
            if p:
                h = p*scale
                svg.append(f'<rect x="{x(d)-4.5:.1f}" y="{base-max(0, sign*h):.2f}" '
                           f'width="9" height="{h:.2f}" fill="{color}"/>')
        peak = max(data, key=data.get)
        label = f"{peak}D  ·  {data[peak]:.2f}%"
        if sign == 1:
            text(x(peak)+13, base-data[peak]*scale+6, label, 21, color, bold=True)
        else:
            text(x(peak), base+data[peak]*scale+19, label, 21, color, "middle", True)
    for d in (1, *range(4, 97, 4)):
        text(x(d), 856, d, 19, INK, "middle")
    text(742, 893, "Dimension", 23, INK, "middle", True)
    return "\n".join(svg + ["</g>", "</svg>", ""])


def number(value, rounding):
    """Seven significant digits with a single display convention across classes."""
    with localcontext() as ctx:
        ctx.prec = 7
        ctx.rounding = rounding
        rounded = Decimal(value.numerator)/value.denominator
        if rounded < Decimal("0.0001"):
            return f"{rounded:.6e}"
        return str(rounded)


def values(d, lower, upper):
    """Use one rounded approximation when the exact optimum is recorded."""
    top = upper[d][-1]
    low = Q(density(d, lower[d][-1].q))
    if d == 1 or top.kind == "optimum":
        approx = "**"+number(low, ROUND_FLOOR)+"**"
        return approx, approx
    return number(low, ROUND_FLOOR), number(top.q, ROUND_CEILING)


def summary(lower, upper, lattice_lower, lattice_upper):
    out = [BEGIN, "",
           "[![Density bounds for unrestricted and lattice packings, with relative differences by dimension]"
           "(records/density-bounds.svg)](records/density-bounds.svg)", "",
           f"**Record changes · {date.fromisoformat(START):%d %B} – {date.fromisoformat(END):%d %B %Y}**", "",
           "| History | Strict improvements | By this project | Dimensions improved | Data |",
           "|:--|--:|--:|--:|:--|"]
    for title, page, csv, a, scope in [
        ("General lower", "README", "chronology", lower, None),
        ("General upper", "UPPER", "upper", upper, "general"),
        ("Lattice lower", "LATTICE-LOWER", "lattice-lower", lattice_lower, None),
        ("Lattice upper", "LATTICE-UPPER", "lattice-upper", lattice_upper, "lattice"),
    ]:
        direct = [e for steps in a.values() for e in steps if e.when >= START and
                  (e.kind == "race" if not scope else e.scope == scope and e.kind != "derived")]
        counts = Counter(e.credit for e in direct)
        out.append(f"| [{title}](records/{page}.md#contributors) | **{len(direct)}** | "
                   f"{counts[PROJECT]} | {len({e.d for e in direct})} | [CSV](records/{csv}.csv) |")
    out += ["", "Each row counts strict improvements in its own class. A general upper bound can also "
            "tighten the lattice bound without earning a second credit. The bars compare the two classes "
            "at the latest date. [Sources and counting rules](records/METHODS.md)", "",
            "## Bounds by dimension", "",
            "Select a value for its history, contributors and proof links. **Bold pairs** show the "
            "same optimum as a truncated decimal. Elsewhere lower bounds round down "
            "and upper bounds round up. The archive includes recent results awaiting independent review.", ""]
    for first in range(1, 97, 24):
        out.extend(["<details open>" if first == 1 else "<details>",
                    f"<summary><strong>Dimensions {first}–{first+23}</strong></summary>", "",
                    "| n | General lower | General upper | Lattice lower | Lattice upper |",
                    "|--:|--:|--:|--:|--:|"])
        for d in range(first, first+24):
            row = (*values(d, lower, upper), *values(d, lattice_lower, lattice_upper))
            pages = (path(d), "UPPER.md", "LATTICE-LOWER.md", "LATTICE-UPPER.md")
            links = [f"[{q}](records/{page}#{d}d)" for q, page in zip(row, pages, strict=True)]
            out.append(f"| {d} | " + " | ".join(links) + " |")
        out.extend(["", "</details>", ""])
    return "\n".join(out+[END_MARK])


def outputs(*archives):
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert text.count(BEGIN) == text.count(END_MARK) == 1
    before, remaining = text.split(BEGIN)
    _, after = remaining.split(END_MARK)
    return {"density-bounds.svg": chart(*archives),
            "../README.md": before + summary(*archives) + after}
