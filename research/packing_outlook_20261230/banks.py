"""E7^4 over D7 and a half-shift. Requires the depth.cpp result."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "mixed_neighbors39_20261229"))
from neighbors import SLOPES, check, cliques, distance_table, tables, tag


def labels():
    d = distance_table(tables(), SLOPES)
    masks = {7: 0, 11: 25, 13: 24, 14: 23}
    check(set(np.flatnonzero(d.max(1) > 12)) == set(masks), "deep masks")
    lines = []
    for m, slope in masks.items():
        line = [tag(slope, t) for t in range(128)]
        for old in lines:
            check(set(line) & set(old) == {0, 4096}, "intersection")
        lines.append(line)
        check(sum(d[m] == 13) == 72 == sum(d[m, line] == 13), "syndromes")
        ids = np.bitwise_xor.outer(line, line)
        a, b = d[0, ids] >= 12, d[m, ids] == 13
        if m == 7:
            A, B = a, b
        check(np.array_equal(a, A) and np.array_equal(b, B), "same graphs")
    for m, n in combinations(masks, 2):
        check(d[m ^ n].max() <= 10, "different masks")
    # Normalize the first X to syndrome 0. Restrict to its neighbors.
    nb = np.flatnonzero(A[0])
    count = 0
    for part in cliques(A[np.ix_(nb, nb)]):
        if len(part) == 4:
            w = [0, *nb[part]]
            y = B[w].all(axis=0)
            x = A[w].all(axis=0) & B[:, y].any(axis=1)
            check(x.sum() == 1, "unique sixth label")
            count += 1
    check(count == 10080, "five-clique count")
    print(count, "normalized five-cliques, unique sixth label")


def sign_bound(pairs, singles, parity):
    # Forbid seven hits. Group six-hit sign patterns sharing five
    # marked sites, bounding the number chosen by one per group.
    groups = set()
    small = 0
    for signs in product((0, 1), repeat=7):
        if sum(signs) % 2 != parity:
            continue
        hits = {(i, signs[i]) for i in range(pairs)}
        hits.update((i, 0) for i in range(pairs, pairs+singles) if signs[i] == 0)
        if len(hits) < 6:
            small += 1
        if len(hits) != 6:
            continue
        if (pairs, singles) in ((5, 1), (6, 0)):
            # Flipping the first pair and the empty axis changes hit #6.
            groups.add(tuple(signs[1:6]))
        elif pairs in (4, 5):
            # For fixed pair signs and parity, distinct six-hit sets
            # share five sites when the other axes are all singletons.
            groups.add(tuple(signs[:pairs]))
        else:
            groups.add(signs)
    return small + len(groups)


def main():
    labels()
    caps = []
    for t in range(15):
        u = 64 if t <= 10 else max(sign_bound(a, t-2*a, e)
                                   for a in range(t-7, t//2+1) for e in (0, 1))
        check(32*t+3*u <= 512, "incidence bound")
        caps.append(u)
    print("upper bounds on u, t=10..14", caps[10:])
    check(Q(2*512, 14*32+64*3) == Q(8, 5), "two banks")
    check(Q(3, 2)*Q(4, 5)**2 == Q(24, 25), "density squared")
    # Horizontal and vertical squared scales h,s >= 1.
    h, s5, s7 = (Q(k, 1000) for k in (1017, 1094, 1067))
    check(min(h**28, s5**5, s7**7) > Q(25, 16), "scale cutoff")
    check(Q(13, 2)*h+Q(5, 4)*s5 < 8, "D5 matching")
    check(6*h+Q(7, 4)*s7 < 8 and 5*h+2*s7 < 8 and 4*s7 < 8, "D7 hits")


if __name__ == "__main__":
    main()
