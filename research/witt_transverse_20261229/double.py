"""A primitive 2308-site example with transverse period four in one axis."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import tomllib

from construction import A, D, cell
from frame import check

PERIODS = (4,)+(2,)*9+(32,)
FILE = Path(__file__).with_name('double.toml')


def pairs(row, group, transverse, block):
    return transverse[0] % 2 if group == A else 0


def coordinates():
    points = []
    for i in range(2):
        points.extend(cell((i,)+(0,)*9, choose=pairs))
    base = points[0]
    return sorted(tuple(F(x-y, d*D) % 1 for x, y, d in zip(p, base, PERIODS))
                  for p in points)


def measure(vectors):
    from math import prod, lcm

    scale = lcm(*(x.denominator for v in vectors for x in v))
    periods = [p*scale for p in PERIODS]
    pts = [tuple(int(x*p) for x, p in zip(v, periods)) for v in vectors]
    check(len(set(pts)) == len(pts) == 2308)
    check(F(len(pts), prod(PERIODS)) == F(577, 16384))
    levels = Counter(p[-1] for p in pts)
    # Check every potential axial shift, then use a level with two
    # points to restrict a horizontal period to a single candidate.
    height = periods[-1]
    check(not any(all(levels[(z+h) % height] == v for z, v in levels.items())
                  for h in levels if h and levels[h] == levels[0]))
    z = next(z for z, n in levels.items() if n == 2)
    a, b = [p for p in pts if p[-1] == z]
    lookup = set(pts)
    check(any(tuple((x+y-u) % p for x, y, u, p in zip(q, b, a, periods))
              not in lookup for q in pts))

    contacts = [2*PERIODS.count(2)]*len(pts)
    for i, j in combinations(range(len(pts)), 2):
        u, v = pts[i], pts[j]
        h = abs(u[-1]-v[-1])
        if min(h, height-h) > 2*scale:
            continue
        dist = 0
        count = 1
        for x, y, p in zip(u, v, periods):
            gap = abs(x-y)
            dist += min(gap, p-gap)**2
            if gap*2 == p:
                count *= 2
        check(dist >= 4*scale**2)
        if dist == 4*scale**2:
            contacts[i] += count
            contacts[j] += count
    return min(contacts), max(contacts), sum(contacts)


def export(vectors):
    matrix = [[p*p*int(i == j) for j in range(11)] for i, p in enumerate(PERIODS)]
    lines = [
        "[dimension_11.double]",
        'name = "11D transverse pairing switch"',
        "dimension = 11",
        f"number_of_translates = {len(vectors)}",
        'squared_center_density = "332929/268435456"',
        f"maximum_number_of_contacts = {measure(vectors)[1]}",
        "",
        "gram_matrix = [" + ",\n".join(map(str, matrix)) + "]",
        "",
        "translation_vectors = [" + ",\n".join(str(list(map(str, p)))
                                                 for p in vectors) + "]",
    ]
    FILE.write_text("\n".join(lines)+"\n")


def direct():
    with FILE.open("rb") as f:
        record = tomllib.load(f)["dimension_11"]["double"]
    check(record["dimension"] == 11 and record["number_of_translates"] == 2308)
    check(F(record["squared_center_density"]) == F(577, 16384)**2)
    check(record["gram_matrix"] ==
          [[p*p*int(i == j) for j in range(11)] for i, p in enumerate(PERIODS)])
    vectors = [tuple(map(F, v)) for v in record["translation_vectors"]]
    check(all(len(v) == 11 and all(0 <= x < 1 for x in v) for v in vectors))
    lo, hi, total = measure(vectors)
    check(hi == record["maximum_number_of_contacts"])
    print(f"PASS. Primitive cell, 2308 sites, minimum 2, contacts {lo}..{hi}, "
          f"sum {total}.")
    check(vectors == coordinates())


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        export(coordinates())
    direct()
