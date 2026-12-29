"""Finite ingredients for the 11D slab theorem. Python 3.10+, no dependencies."""
from fractions import Fraction as F
from itertools import combinations

FULL = 1023
MATCH = [3 << i for i in range(0, 10, 2)]


def check(ok):
    if not ok:
        raise ArithmeticError("failed slab certificate")


def witt():
    rows = [0] + [sum(1 << ((i+j) % 11) for i in (0, 1, 3, 4, 5, 9))
                  for j in range(11)]
    hexads = {a ^ b ^ m for a, b in combinations(rows, 2) for m in (0, 4095)}
    check(len(hexads) == 132 and all(x.bit_count() == 6 for x in hexads))
    q = sorted(x for x in hexads if x < 1024)
    o = sorted(x & FULL for x in hexads if 1024 <= x < 2048)
    check(len(q) == 30 and len(o) == 36)
    return q, o


def check_design(blocks):
    check(len(blocks) == len(set(blocks)) == 66)
    check(all(x.bit_count() == 5 for x in blocks))
    for b in range(2048):
        if b.bit_count() == 4:
            check(sum(b & x == b for x in blocks) == 1)
    # Strict rounding exclusions from the closest binary shell alone.
    for b in range(2048):
        if not 2 <= b.bit_count() <= 8:
            continue
        masks = [x ^ b for x in blocks]
        d = min(map(int.bit_count, masks))
        shell = [s for s in masks if s.bit_count() == d]
        k = len(shell)
        counts = [sum((s >> j) & 1 for s in shell) for j in range(11)]
        check(sum(max(k, 4*p) for p in counts) < 16*k)
    # A corner with two zero bits. One incident matching edge plus the
    # shell of blocks avoiding both zero bits suffices, for any matching.
    for i, j in combinations(range(11), 2):
        missing = (1 << i) | (1 << j)
        b = 2047 ^ missing
        shell = [x ^ b for x in blocks if x & missing == 0]
        k = len(shell)
        check(k == 18)
        for h in range(11):
            if h in (i, j):
                continue
            for other in (i, j):
                edge_diff = (1 << other) | (1 << h)
                counts = [sum((s >> l) & 1 for s in shell)
                          + k*((edge_diff >> l) & 1) for l in range(11)]
                check(sum(max(2*k, 4*p) for p in counts) < 32*k)


def norm_lemma():
    # Extreme points of sorted x >= 0, top three sum <= 1, total <= 5/2.
    for i in range(1, 11):
        u = min(F(1, min(i, 3)), F(5, 2*i))
        check(i*u*u <= 1)
        for j in range(i+1, 11):
            a, b = min(i, 3), min(j, 3)
            det = a*j-b*i
            if det == 0:
                continue
            s, t = (j-F(5, 2)*b)/det, (F(5, 2)*a-i)/det
            if min(s, t) >= 0:
                check(i*(s+t)**2+(j-i)*t*t <= 1)


def arithmetic():
    # All lengths below are in thousandths. Each upper bound on f(x)
    # uses (1000-f)^2 <= x(2000-x).
    for x, u in [(414, 190), (404, 198), (356, 236), (280, 307),
                 (10, 859), (500, 134), (870, 9), (860, 11)]:
        check((1000-u)**2 <= x*(2000-x))
    check(5 * 894**2 < 4 * 1000**2)
    check(1375**2 < 2_000_000 + 894_000 - 1_000_000)
    check(780**2 <= 375*1625)
    for r in (0, 220):
        check((1414 + F(21, 100)*r)**2 <= 2_000_000 + 894*r-r*r)
    # Axial propagation at the vertices of each convex region.
    for r in (0, 190):
        for y, t in [(0, 1000), (404, 198)]:
            check((2000-414-F(21, 100)*r+y)**2+(r+t)**2 < 4_000_000)
    for x, r, cases in [(404, 198, [(0, 1000), (356, 236)]),
                         (356, 236, [(10, 859), (280, 307)])]:
        for y, t in cases:
            check((2000-x+y)**2+(r+t)**2 < 4_000_000)
    check((2000-2*280)**2+(2*307)**2 < 4_000_000)
    # A lateral excursion must point towards a column that is not full.
    check(1654**2+(236+888)**2 < 4_000_000)
    check(3*875**2 > 1_000_000 and 860**2 + 134**2 < 875**2)
    check(870**2 + 134**2 < 888**2)
    check(880**2+9**2 < 888**2)
    check(1120**2+9**2 < 1121**2)
    check(2000-1121 > 875)
    check(1120**2 + 1000**2 < (2000-9-11)**2)
    check(1060**2+(236+11)**2+(2000-356+11)**2 < 4_000_000)
    check(2*1120**2 < (2000-18)**2)
    check(F(2, 3) < F(6, 8) and F(4, 5) < F(7, 8))


def witness(q, o):
    # Cohn's nine offsets in a Witt frame, with an all-ones glide.
    # Both the gap between the last two rows and the wrap are tested.
    scale = 1000
    points = []
    for z in range(16):
        for w in (o if z % 2 else q + MATCH):
            points.append(([scale*((w >> i) & 1) for i in range(10)], scale*z))
    for z, j, t in [(-585, 0, 1), (1406, 0, -195), (3361, 0, 230),
                    (5292, 0, -293), (7000, 1, -1000), (8708, 0, -293),
                    (10639, 0, 230), (12594, 0, -195), (14585, 0, 1)]:
        p = [scale]*10
        p[j] += t
        points.append((p, z))
    check(len(points) == 577)
    for (p, z), (r, w) in combinations(points, 2):
        for h in (-1, 0, 1):
            dz = z-w+16*scale*h
            if abs(dz) < 2*scale:
                d2 = dz*dz + sum(((a-b+(h+1)*scale) % (2*scale)-scale)**2
                                 for a, b in zip(p, r))
                check(d2 >= 4*scale**2)
    check(F(len(points), 16*1024) == F(577, 16384))


if __name__ == "__main__":
    q, o = witt()
    for flip in (0, FULL):
        blocks = [(FULL ^ x) | 1024 for x in q] + [x ^ flip for x in o]
        check_design(blocks)
    norm_lemma()
    arithmetic()
    witness(q, o)
    print("PASS 11D. Two Witt orientations, rounding, propagation, column count.")
    print("577 sites, squared minimum 4, center density 577/16384.")
