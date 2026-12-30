"""Generate the README figure from the same rational bounds as the tables."""

from html import escape
from math import log10

from history import contributor
from history import DIMS, END, START, V2, gain

INK = "#122335"
SLATE = "#4d647c"
RED = "#b22e22"
TEAL = "#006c69"
LINE = "#94a9be"
GRID = "#cdd9e4"


def draw(archive, opening, totals, ranking, *, lattice=False):
    title = ("Lattice" if lattice else "Sphere") + " packing lower bounds in dimensions 1–96"
    current = {d: archive[d][-1] for d in DIMS}
    count = sum(row[1] for row in totals)
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="930" viewBox="0 0 1500 930" '
        'role="img" aria-labelledby="title description">',
        f'<title id="title">{title}</title>',
        f'<desc id="description">Occupied fractions on a log scale, {START} through {END}. '
        f'{count} strict advances in {len(ranking)} dimensions. See records/README.md for the data.</desc>',
        '<rect width="1500" height="930" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    def text(x, y, value, size=20, color=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}"'
                   f' fill="{color}"{weight}>{escape(str(value))}</text>')

    def line(x1, y1, x2, y2, color=INK, width=1, dash=False):
        style = ' stroke-dasharray="4 4"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{color}"'
                   f' stroke-width="{width}"{style}/>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w:.1f}" height="{h}" fill="{color}"/>')

    def dot(x, y, color, radius=5.8):
        if color == TEAL:
            svg.append(f'<path d="M{x:.1f} {y-9:.1f}l9 9 -9 9 -9 -9Z" fill="{TEAL}" stroke="white"/>')
        else:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{color}" stroke="white"/>')

    def x(d):
        return 119 + (d - 1) * 13.95

    def y(d, q):
        return 154 - 15.0 * log10(q * V2[d])

    def color(d):
        if current[d].kind != "race":
            return SLATE
        return RED if current[d].credit == totals[0][0] else TEAL

    text(46, 54, title, 38, bold=True)
    text(1454, 51, f"{START[8:]} November – {END[8:]} December {END[:4]}", 23, SLATE, "end")
    line(46, 76, 1454, 76, width=1.6)
    text(47, 115, "Occupied fraction Δ  ·  logarithmic scale", 23, bold=True)
    line(552, 108, 590, 108, LINE, 2, True)
    text(600, 115, "Opening bound", 21, SLATE)
    for left, col, txt in ((803, SLATE, "Unchanged"), (986, RED, "Project improvement"),
                           (1261, TEAL, "Cohn or Kummer")):
        if lattice and col == TEAL:
            continue
        dot(left, 108, col)
        text(left + 16, 115, txt, 21, col)
    super_digits = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    for k in range(23):
        v = 154 + 30*k
        if k % 3 == 0:
            line(103, v, 1455, v, GRID, dash=True)
            tick = "1" if k == 0 else "10" + str(-k).translate(super_digits)
            text(89, v + 7, tick, 21, SLATE, "end")
        line(98, v, 103, v, SLATE)
    line(103, 144, 103, 830)
    line(103, 830, 1455, 830)
    for d in DIMS:
        major = d == 1 or d % 4 == 0
        line(x(d), 830, x(d), 840 if major else 835, SLATE)
        if major:
            text(x(d), 863, d, 19, INK, "middle")
    text(776, 893, "Dimension", 22, INK, "middle", True)
    for d in range(2, 97):
        a = d - 1
        line(x(a), y(a, opening[a]), x(d), y(d, opening[d]), LINE, 2, True)
        line(x(a), y(a, current[a].q), x(d), y(d, current[d].q),
             RED if color(a) == color(d) == RED else LINE, 1.8)
    for d in DIMS:
        top, bottom = y(d, current[d].q), y(d, opening[d])
        if bottom > top + 6:
            line(x(d), top, x(d), bottom, LINE)
            dot(x(d), bottom, LINE, 3.2)
        dot(x(d), top, color(d))

    for d, name, dx, dy in [(8, "8D · E₈", -5, 44), (24, "24D · Leech", 9, -42),
                            (36, "36D", -34, 55), (48, "48D · P₄₈", 30, -42),
                            (64, "64D", -43, 53), (72, "72D · Γ₇₂", 30, -43),
                            (76, "76D", -45, 54), (88, "88D", -20, 59),
                            (96, "96D", -3, -58)]:
        h, v = x(d), y(d, current[d].q)
        line(h, v + (9 if dy > 0 else -9), h+dx, v + dy + (-20 if dy > 0 else 8), LINE)
        text(h+dx, v+dy, name, 20, color(d), "middle", True)

    # Inset in each empty corner of the logarithmic plot.
    rect(143, 412, 488, 387, "white")
    text(166, 448, "Largest gains by dimension", 27, RED, bold=True)
    text(166, 477, "Change from the opening comparison", 20, SLATE)
    maximum = float(gain(ranking[0][1]))
    for i, (d, ratio) in enumerate(ranking[:8]):
        pos, value = 513 + i * 36, float(gain(ratio))
        text(216, pos + 7, f"{d}D", 21, INK, "end", True)
        rect(234, pos - 8, 244 * value / maximum, 16, RED)
        label = f"{value:,.1f}".removesuffix(".0")
        text(602, pos + 7, f"+{label}%", 21, RED, "end", True)
    line(233, 495, 233, 783)
    rect(895, 157, 559, 231, "white")
    text(913, 194, f"{count} increases in {len(ranking)} dimensions", 27, bold=True)
    for left, val in ((913, "Contributor"), (1180, "Increases"), (1292, "Dimensions"), (1427, "Still ahead")):
        text(left, 233, val, 19, SLATE, "start" if left == 913 else "end")
    line(912, 244, 1431, 244, SLATE)
    for i, (who, n, dims, final) in enumerate(totals):
        pos = 272 + i * 39
        col = RED if i == 0 else TEAL
        if i % 2 == 0:
            rect(912, pos - 26, 519, 37, "#f2f5f8")
        text(920, pos, contributor(who), 20, col, bold=True)
        for left, val in ((1180, n), (1292, dims), (1427, final)):
            text(left, pos, val, 20, col, "end", True)
    line(912, 246 + len(totals)*39, 1431, 246 + len(totals)*39, SLATE)
    text(47, 913, ("Lattice" if lattice else "Unrestricted") + " packings  ·  strict gains only", 18, SLATE)
    text(1454, 913, "Sources and calculation in records/", 18, SLATE, "end")
    return "\n".join(svg + ["</g>", "</svg>", ""])


def ceilings(general, restricted):
    """Compare the two upper envelopes, with the ratio below the log plot."""
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1400" height="670" viewBox="0 0 1400 670" '
        'role="img" aria-labelledby="title description">',
        '<title id="title">Sphere packing upper bounds, dimensions 1–96</title>',
        f'<desc id="description">Occupied fractions through {END}. The lower panel shows how '
        'much tighter the lattice ceiling is relative to the general ceiling.</desc>',
        '<rect width="1400" height="670" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    def text(x, y, value, size=20, color=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}"'
                   f' fill="{color}"{weight}>{escape(str(value))}</text>')

    def x(d):
        return 95+13*(d-1)

    text(42, 48, "Sphere packing upper bounds in dimensions 1–96", 35, bold=True)
    text(1340, 46, "Through 29 December 2026", 22, SLATE, "end")
    svg.append(f'<path d="M42 67H1350" stroke="{INK}"/>')
    text(43, 102, "Occupied fraction Δ   ·   logarithmic scale", 22, bold=True)
    text(878, 102, "●  All packings", 22, RED, bold=True)
    text(1080, 102, "◆  Lattices", 22, TEAL, bold=True)
    text(1240, 102, "●  Equal", 22, SLATE, bold=True)
    for k in range(0, 15, 2):
        y = 131 + 22*k
        text(77, y+6, f"10⁻{str(k).translate(str.maketrans('0123456789','⁰¹²³⁴⁵⁶⁷⁸⁹'))}" if k else "1",
             18, SLATE, "end")
        svg.append(f'<path d="M87 {y}H1340" stroke="{GRID}" stroke-dasharray="3 3"/>')
    for archive, color in [(general, RED), (restricted, TEAL)]:
        ys = {d: 131-22*log10(archive[d][-1].q) for d in DIMS}
        path = " ".join(f"{x(d)},{ys[d]:.2f}" for d in DIMS)
        svg.append(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="1.7"/>')
        for d, y in ys.items():
            same = general[d][-1].q == restricted[d][-1].q
            if same or archive is general:
                svg.append(f'<circle cx="{x(d)}" cy="{y:.2f}" r="4.3" fill="{SLATE if same else RED}"/>')
            else:
                svg.append(f'<path d="M{x(d)} {y-5:.2f}l5 5 -5 5 -5 -5Z" fill="{TEAL}"/>')
    gaps = {d: 100*(1-restricted[d][-1].q/general[d][-1].q) for d in DIMS}
    text(92, 495, "Reduction from restricting to lattices", 22, bold=True)
    text(1338, 495, "Same upper bound in 49–96D", 21, SLATE, "end")
    for d, p in gaps.items():
        h = float(p)*2
        svg.append(f'<rect x="{x(d)-4}" y="{604-h:.2f}" width="8" height="{h:.2f}" fill="{TEAL}"/>')
    d = max(gaps, key=gaps.get)
    text(760, 555, f"Largest difference in {d}D  ·  {float(gaps[d]):.2f}%", 22, TEAL, bold=True)
    for p in (0, 20, 40):
        text(77, 610-2*p, f"{p}%", 17, SLATE, "end")
        svg.append(f'<path d="M87 {604-2*p}H1340" stroke="{GRID}"/>')
    for d in [1, *range(4, 97, 4)]:
        text(x(d), 630, d, 18, INK, "middle")
    text(705, 658, "Dimension", 20, INK, "middle")
    return "\n".join(svg + ["</g>", "</svg>", ""])
