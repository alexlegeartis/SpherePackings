"""Generate a two-page, print-ready table from the certified decimal strings."""

import csv
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
START = r"""\documentclass[10pt,a4paper]{article}
\usepackage[margin=16mm,top=16mm,bottom=15mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{newpxtext,newpxmath,booktabs,microtype}
\usepackage[scaled=.97]{sourcesanspro}
\usepackage[table]{xcolor}
\definecolor{ink}{HTML}{15374D}
\definecolor{sea}{HTML}{006355}
\definecolor{blue}{HTML}{265DB6}
\definecolor{pale}{HTML}{EFF4F6}
\pagestyle{empty}\setlength{\parindent}{0pt}
\setlength{\tabcolsep}{4pt}
\begin{document}
\sffamily\color{ink}
"""
HEADER = r"""{\bfseries SPHERE PACKINGS\quad / \quad NUMERICAL APPENDIX\hfill 30 DECEMBER 2026}\par\medskip
{\fontsize{21}{24}\selectfont\bfseries Upper bounds on packing density\hfill\color{sea}@RANGE@D}\par\smallskip
Both scopes use occupied volume fraction. Each upper endpoint \(U\) is printed in full.
\(U/L\) uses the recorded lower endpoint. \textit{Day \%} gives the cumulative relative decrease across the four studies on 30 December.
Ratios and percentages are rounded.\par\medskip
{\color{sea}\bfseries T\quad Four-point certificate}\qquad
{\color{blue}\bfseries H\quad Ordinary harmonic certificate}\qquad
\textbf{Unmarked}\quad Inherited in the final study\par\medskip
\begin{center}
\fontsize{9.5}{11.6}\selectfont
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}r rrr rrr@{}}
\toprule
&\multicolumn{3}{c}{\bfseries All packings}&\multicolumn{3}{c}{\bfseries Lattices only}\\
\cmidrule(lr){2-4}\cmidrule(l){5-7}
\bfseries Dim. & \bfseries Upper \(U\) & \bfseries \(U/L\) & \bfseries Day \% & \bfseries Upper \(U\) & \bfseries \(U/L\) & \bfseries Day \% \\
\midrule
"""
FOOTER = r"""\bottomrule
\end{tabular*}
\end{center}
\small\textbf{Reference}\quad The initial values are in the first 30 December comparison table. A dash means no change.
For the underlying decimal values, the last study's gains and certificate paths, see \texttt{bounds-1-96.csv}.\hfill @PAGE@ / 2
"""


def display(value, precision=None):
    v = Decimal(value)
    if precision is None:
        text = value
    elif v == 0:
        return r"\textemdash"
    else:
        text = (
            f"{v:.{precision}g}"
            if Decimal("0.0001") <= v < 100000
            else f"{v:.{precision - 1}E}"
        )
    a, _, b = text.upper().partition("E")
    if precision is not None and "." in a:
        a = a.rstrip("0").rstrip(".")
    if b:
        a += r"\cdot 10^{" + str(int(b)) + "}"
    return r"\(" + a + r"\)"


def group(row, scope):
    def val(k):
        return row[scope + "_" + k]

    u = display(val("upper"))
    kind = val("method")
    if kind != "previous":
        color, token = {"tetrahedron": ("sea", "T"), "harmonics": ("blue", "H")}[kind]
        u = r"{\color{" + color + r"}\bfseries " + token + r"\enspace " + u + "}"
    return [
        u,
        display(val("upper_over_lower"), 5),
        display(val("dec30_gain_percent"), 4),
    ]


def main():
    with (HERE / "bounds-1-96.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [int(r["n"]) for r in rows] == list(range(1, 97))
    print(START)
    for page in [0, 1]:
        if page:
            print(r"\newpage")
        print(HEADER.replace("@RANGE@", "49--96" if page else "1--48"))
        for i, row in enumerate(rows[page * 48 : page * 48 + 48]):
            if i % 2:
                print(r"\rowcolor{pale}")
            print(
                " & ".join(
                    [
                        r"\textbf{" + row["n"] + "}",
                        *group(row, "general"),
                        *group(row, "lattice"),
                    ]
                )
                + r"\\"
            )
            if i % 8 == 7 and i != 47:
                print(r"\addlinespace[2.2pt]")
        print(FOOTER.replace("@PAGE@", str(page + 1)))
    print(r"\end{document}")


if __name__ == "__main__":
    main()
