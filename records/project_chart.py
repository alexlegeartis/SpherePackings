"""Plot one density series with its own project comparisons."""

from datetime import date
from html import escape
from math import log10

from chart import GRID, INK, LINE, SLATE, TEAL, RED
from participation import panel, ranges
from references import reference
from history import DIMS, END, PROJECT, V2, density


def draw(spec, archive, rows):
    color = {"general-lower": TEAL, "general-upper": RED,
             "lattice-lower": "#235d9c", "lattice-upper": "#85405d"}[spec.name]
    change = "increase" if spec.higher else "reduction"
    # Keep the full curve, but don't rank a drop across decades as a recent gain.
    ranked = [d for d, r in rows.items() if not r.classical_start]
    rank_limit = max(ranked)
    ranking = sorted(ranked, key=lambda d: -rows[d].percent)
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="CANVAS" viewBox="0 0 1440 CANVAS" '
        'role="img" aria-labelledby="title description">',
        f'<title id="title">{escape(spec.title)} in dimensions 1–96</title>',
        f'<desc id="description">Latest occupied fractions as of {END}. The largest project '
        f'{change} through {rank_limit}D is in {ranking[0]}D. See the table for sources.</desc>',
        '<rect width="1440" height="CANVAS" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    def text(x, y, label, size=22, fill=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{fill}" text-anchor="{anchor}" '
                   f'font-size="{size}"{weight}>{escape(str(label))}</text>')

    def line(x1, y1, x2, y2, stroke=LINE, width=1, dash=False):
        rule = ' stroke-dasharray="4 5"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{stroke}" '
                   f'stroke-width="{width}"{rule}/>')

    def rect(x, y, width, height, fill="white", title=None):
        if title:
            svg.append(f'<rect x="{x:.9f}" y="{y}" width="{width:.12g}" height="{height}" fill="{fill}">'
                       f'<title>{escape(title)}</title></rect>')
            return
        svg.append(f'<rect x="{x}" y="{y}" width="{width:.2f}" height="{height}" fill="{fill}"/>')

    def dot(x, y, style):
        ink = "#798da0" if style == "other" else color
        fill = "white" if style == "later" else ink
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.1" fill="{fill}" '
                   f'stroke="{ink}" stroke-width="2.3"/>')

    def x(d):
        return 110 + 13.35*(d-1)

    def y(d):
        q = archive[d][-1].q
        exponent = log10(q*V2[d])/2 if spec.higher else log10(q)
        return 142 - exponent*scale

    scale = 24.5 if spec.higher else 36
    text(43, 52, spec.title+" in dimensions 1–96", 38, bold=True)
    text(1395, 50, date.fromisoformat(END).strftime("%d %B %Y"), 24, SLATE, "end")
    line(43, 73, 1395, 73, INK, 1.6)
    text(43, 111, "Occupied fraction Δ (log scale)", 24, bold=True)
    later = {}
    for d, row in rows.items():
        if row.latest != row.result:
            later.setdefault(row.latest.credit, []).append(d)
    keys = [(450 if later else 850, "leading", "This project")]
    if later:
        names = ", ".join(f"{who} ({ranges(dims)}D)" for who, dims in later.items())
        keys.append((650, "later", names))
    keys.append((1170, "other", "Reference bounds"))
    for pos, style, label in keys:
        dot(pos, 103, style)
        text(pos+17, 111, label, 22, SLATE if style == "other" else color, bold=True)

    for k in range(0, 23 if spec.higher else 16, 3 if spec.higher else 2):
        v = 142 + scale*k
        tick = "10⁻"+str(k).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
        text(86, v+7, tick if k else "1", 21, SLATE, "end")
        line(98, v, 1394, v, GRID, dash=True)
    for d in range(8, 97, 8):
        line(x(d), 142, x(d), 685, GRID, dash=True)
    line(99, 130, 99, 685, INK)
    line(99, 685, 1394, 685, INK)
    for d in DIMS:
        major = d == 1 or d % 4 == 0
        line(x(d), 685, x(d), 694 if major else 689, SLATE)
        if major:
            text(x(d), 719, d, 20, INK, "middle")
        if d > 1:
            line(x(d-1), y(d-1), x(d), y(d), LINE, 2.4)
    for d in DIMS:
        style = "other" if d not in rows else "leading" if rows[d].result == rows[d].latest else "later"
        dot(x(d), y(d), style)

    for d, dx, dy in [(8, -12, 57), (24, 21, -47), (48, 25, -50), (72, -28, 57), (96, -8, -54)]:
        label = {8: "8D (E₈)", 24: "24D (Leech)"}.get(d, f"{d}D")
        line(x(d), y(d)+(9 if dy > 0 else -9), x(d)+dx, y(d)+dy+(-22 if dy > 0 else 8))
        text(x(d)+dx, y(d)+dy, label, 21, INK, "middle", True)
    text(742, 756, "Dimension", 24, INK, "middle", True)

    # Keep the insets clear of the curve at both vertical scales.
    rect(120, 385, 497, 279)
    suffix = f" in {min(ranked)}–{rank_limit}D" if len(ranked) != len(rows) else ""
    text(143, 419, f"Largest {change}s"+suffix, 27, color, bold=True)
    text(143, 449, "This project vs. starting record", 21, SLATE)
    for i, d in enumerate(ranking[:5]):
        v = 483+38*i
        p = rows[d].percent
        text(200, v+7, f"{d}D", 22, INK, "end", True)
        rect(217, v-9, 240*float(p/rows[ranking[0]].percent), 18, color)
        label = f"{p:,.2f}".rstrip("0").rstrip(".")
        text(588, v+7, label+"%", 22, color, "end", True)
    line(216, 466, 216, 652, INK)

    d = spec.focus
    row = rows[d]
    rect(853, 135, 545, 202)
    text(878, 172, f"{row.percent:.6g}% {change} in {d}D", 27, color, bold=True)
    line(878, 186, 1374, 186, INK)
    author, _ = reference("General bound" if row.author == PROJECT else row.author, row.source)
    for i, (who, e) in enumerate([(author, row.previous), ("This project", row.result)]):
        value = float(density(d, e.q)) if spec.higher else float(e.q)
        label = f"{value:.9g}"
        text(878, 218+i*41, f"{who} ({e.when[:4]})", 22, SLATE if not i else INK)
        text(1373, 218+i*41, label, 22, color if i else SLATE, "end", True)
    line(878, 275, 1374, 275)
    text(878, 308, row.result.method, 21, INK)
    height = panel(rows, color, text, line, rect)
    return "\n".join(svg + ["</g>", "</svg>", ""]).replace("CANVAS", str(height))
