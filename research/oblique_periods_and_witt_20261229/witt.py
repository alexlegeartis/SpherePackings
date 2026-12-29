"""Finite checks for the 11D theorem with just the 36 odd rows retained."""
from fractions import Fraction as F
from itertools import combinations, product

from frame import check, witt
from vertices import near_pole, one_missing

FULL = 1023
PAIRS = [i for i in range(1024) if i.bit_count() == 2]


def design(tetrads, odd):
    check(len(tetrads) == 30 and len(odd) == 36)
    check(all(x.bit_count() == 4 for x in tetrads))
    check(all(x.bit_count() == 5 for x in odd))
    check(min((x ^ y).bit_count() for x, y in combinations(odd, 2)) == 4)
    for i in range(1024):
        if i.bit_count() == 3:
            check(sum(x & i == i for x in tetrads) == 1)
            check(sum(x & i == i for x in odd) == 3)
    for pair in PAIRS:
        family = [x ^ pair for x in odd if x & pair == pair]
        check(len(family) == 8)
        for j in range(10):
            if pair >> j & 1:
                continue
            through = [x for x in family if x >> j & 1]
            check(len(through) == 3)
            check((through[0] | through[1] | through[2]).bit_count() == 7)


def rounding(tetrads, odd):
    # Units of one half in the final endpoint comparison.
    pure = set(tetrads) | {t ^ FULL for t in tetrads}
    found = set()
    for b in range(1024):
        if not 3 <= b.bit_count() <= 7:
            continue
        masks = [b ^ x for x in odd]
        d = min(x.bit_count() for x in masks)
        shell = [x for x in masks if x.bit_count() == d]
        if d == 1:
            shell = shell*8 + [x for x in masks if x.bit_count() == 3]
        n = len(shell)
        counts = [sum(x >> j & 1 for x in shell) for j in range(10)]
        score = sum(max(n, 4*p) for p in counts)
        check(score <= 12*n)
        if score < 12*n:
            continue
        # A bit in e means rounding error 1/2, absent means zero.
        forced = sum(1 << j for j, p in enumerate(counts) if 4*p < n)
        ties = [1 << j for j, p in enumerate(counts) if 4*p == n]
        for choice in product((0, 1), repeat=len(ties)):
            e = forced + sum(x*d for x, d in zip(choice, ties))
            if min(e.bit_count()+4*(x & ~e).bit_count() for x in masks) < 12:
                continue
            if not e:
                found.add(b)
            else:
                check(e in tetrads and (b & ~e) in (0, FULL ^ e))
    check(found == pure)


def mixed(tetrads):
    # In a common frame the two families are indexed by the same 30
    # tetrads. A conflict across families means disjoint indices as sets.
    adj = [sum(1 << j for j, y in enumerate(tetrads) if not x & y)
           for x in tetrads]
    check(all(a.bit_count() == 3 for a in adj))
    sides = [1, 0]
    for _ in range(30):
        for i in range(30):
            for side in range(2):
                if sides[side] >> i & 1:
                    sides[1-side] |= adj[i]
    check(not sides[0] & sides[1] and [s.bit_count() for s in sides] == [15, 15])

    # Split the smaller family A into its parts on the two sides.
    # Their neighborhoods are disjoint. Only total excess <=4 matters.
    buckets = []
    for side in sides:
        subsets = [(0, 0)]
        for i, neighbors in enumerate(adj):
            if side >> i & 1:
                subsets += [(a | (1 << i), h | neighbors) for a, h in subsets]
        group = [[] for _ in range(5)]
        for a, h in subsets:
            d = h.bit_count()-a.bit_count()
            check(d >= 0)
            if d <= 4:
                group[d].append((a, h))
        buckets.append(group)

    cover = [sum(1 << j for j, pair in enumerate(PAIRS) if t & pair == pair)
             for t in tetrads]

    def cap(mask):
        # If >=3 points, matching edges plus at most two half endpoints.
        covered = 0
        while mask:
            i = (mask & -mask).bit_length()-1
            covered |= cover[i]
            mask &= mask-1
        return min(5, max(2, 1+45-covered.bit_count()))

    for t in range(26, 31):
        best, count = 0, 0
        for d in range(31-t):
            for i in range(d+1):
                for a, u in buckets[0][i]:
                    for b, v in buckets[1][d-i]:
                        left = a | b
                        if 2*left.bit_count() > t:
                            continue
                        pool = ((1 << 30)-1) ^ (u | v)
                        bits = [1 << j for j in range(30) if pool >> j & 1]
                        for removed in combinations(bits, 30-t-d):
                            right = pool ^ sum(removed)
                            check(left.bit_count()+right.bit_count() == t)
                            if t >= 29 and not left:
                                continue  # These slabs are counted in runs.
                            count += 1
                            best = max(best, t+cap(left)+cap(right))
        check(best == {26: 34, 27: 34, 28: 35, 29: 33, 30: 34}[t])
        print(f"{t} pure sites, {count} cases after size ordering, cap {best}.")


def arithmetic():
    # Axial checks from ../witt_slabs_and_glides_20261229/slabs11.py.
    # All lengths below are in thousandths. Each upper bound on f(x)
    # uses (1000-f)^2 <= x(2000-x).
    for x, u in [(414, 190), (404, 198), (356, 236), (280, 307),
                 (10, 859)]:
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
    # If b4 < .010, then b4 > -.080 and r4 > .888.
    check(1564**2 + 1236**2 < 4_000_000)
    check(1654**2 + (236+888)**2 < 4_000_000)
    # The cost inequality then forces a single large horizontal coordinate.
    # If two exceed .5 the excess of each over .5 is < .010.
    check(2*80**2 < 2*10*1000-2*10**2)
    check(2*888**2 > 1_000_000+2*80**2 + 8*10**2)
    check(2*888**2 > 1_000_000+2*80**2 + 4*370**2)
    check(2*160**2 > 2*80**2 + 2*130**2)
    check(1654**2 + 1000**2 + (236+160)**2 < 4_000_000)
    for missing in range(3):
        shortest = (8, 4, 1)[missing]
        check(F(shortest, 8)+F(missing, 2) >= 1)
    check((72+F(1, 8))/2048 == F(577, 16384))


if __name__ == "__main__":
    q, o = witt()
    tetrads = [x ^ FULL for x in q]
    for odd in (o, [x ^ FULL for x in o]):
        design(tetrads, odd)
        rounding(tetrads, odd)
    near_pole()
    one_missing()
    mixed(tetrads)
    arithmetic()
    print("PASS. Both signs, odd-layer estimates and axial propagation.")
