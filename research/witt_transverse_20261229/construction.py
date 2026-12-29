"""Transverse choices for the 1154-site cell. Integer units of 1/40000."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from frame import check, witt, FULL

D = 40000
Q, O = witt()
FOUR = ((-585, 1), (1406, -195), (3361, 230), (5292, -293))
A, B = 2, 6   # 0-based starting indices of the switchable groups
PAIRINGS = ((3, 12), (5, 10), (9, 6))


def thue(n):
    return abs(n).bit_count() % 2


def fixed(row, group, transverse, block):
    return 0


def aperiodic(row, group, transverse, block):
    """No perpendicular or axial period, even if all extra shifts vanish."""
    return (sum(map(thue, transverse))+thue(block)) % 2


def doubled(row, group, transverse, block):
    """Switch using a different transverse coordinate at each of ten heights."""
    outside = [i for i in range(10) if not group <= i < group+4]
    return transverse[outside.index(row)] % 2 if row in outside else 0


def zero(k, block, run, end, j):
    return 0


def parity_shift(mask):
    """Generate an index-two horizontal cell for any nonzero ten-bit mask."""
    check(0 < mask <= FULL)

    def toggle(k, block, run, end, j):
        return sum(x for i, x in enumerate(k) if mask >> i & 1) % 2

    return toggle


def cell(k=(0,)*10, block=0, choose=fixed, shift=zero):
    """Return all points indexed by k in Z^10 and block in Z.

    choose(row, group, six outside indices, block) takes values 0,1,2.
    shift(k, block, run, end, j) takes any integer value -1,0,1.
    The returned integer units are 1/D. A few coordinates cross the
    nominal block boundary. Each point has exactly one assigned index.
    """
    check(len(k) == 10)
    points = []
    for run, size in enumerate((5, 4, 4, 5)):
        mask = FULL*(run % 2)
        base = 32*block+8*run

        def add(word, z, offset=0):
            p = [(2*x+((word ^ mask) >> i & 1))*D for i, x in enumerate(k)]
            p[0] += offset
            points.append(tuple(p)+(base*D+z,))

        for t in range(4):
            for word in Q:
                add(word, 2*t*D)
            if size == 5:
                add(3, 2*t*D)
            for group in (A, B):
                transverse = k[:group]+k[group+4:]
                pick = choose(4*run+t, group, transverse, block)
                check(pick in (0, 1, 2))
                for pair in PAIRINGS[pick]:
                    add(pair << group, 2*t*D)
            for word in O:
                add(word, (2*t+1)*D)
            if size == 4 and t < 3:
                add(2, (2*t+1)*D)

        # The runs have four even levels. Exactly one end contributes
        # the off-plane sites in the cyclic word 5,4,4,5.
        left = run in (0, 1)
        for j, (z, offset) in enumerate(FOUR):
            extra = shift(k, block, run, 'L' if left else 'R', j)
            check(-1 <= extra <= 1)
            add(FULL, (z if left else 6000-z)*40+extra, offset*40)
        add(FULL ^ 2, (7 if left else -1)*D)
    check(len(points) == 1154)
    return points


def distance2(p, q):
    # Minimize over translations of the underlying rectangular cell.
    h = abs((p[10]-q[10]+16*D) % (32*D)-16*D)
    if h > 3*D:
        return h*h
    return h*h + sum(((p[i]-q[i]+D) % (2*D)-D)**2 for i in range(10))


def verify():
    # Uniform choices suffice to test interactions in one slice.
    # Distinct edited even planes separate by height. In a single plane,
    # different outside indices differ by a full period somewhere, and
    # every A-pair is disjoint from every B-pair.
    check(F(1154, 32*2**10) == F(577, 16384))
    slack = 10*D*D
    for i, j in product(range(3), repeat=2):
        pts = cell(choose=lambda row, g, t, b: i if g == A else j)
        levels = Counter(p[10] % (32*D) for p in pts)
        check(sum(v for z, v in levels.items() if z % D) == 16)
        check(all((levels[h*D] >= 34) for h in range(32)))
        check(all(any(levels[h*D] != levels[((h+k) % 32)*D]
                      for h in range(32)) for k in range(1, 32)))
        for p, q in combinations(pts, 2):
            s = distance2(p, q)
            check(s >= 4*D*D)
            if p[10] % D or q[10] % D:
                slack = min(slack, s-4*D*D)

    # A shift of at most 1/D for each of two sites changes a short
    # vertical gap by <= 2/D. A longer gap stays above two.
    check(slack == 226*40**2 and slack > 8*D+4)
    def shape(k, recipe, move=zero):
        # Remove the nominal cell offset to compare the actual motifs.
        return [tuple(x-2*t*D for x, t in zip(p, k))+(p[-1],)
                for p in cell(k, choose=recipe, shift=move)]

    for recipe in (doubled, aperiodic):
        original = shape((0,)*10, recipe)
        for i in range(10):
            check(original != shape(tuple(int(j == i) for j in range(10)), recipe))
    toggle = parity_shift(17)
    check(shape((0,)*10, fixed, toggle) != shape((1,)+(0,)*9, fixed, toggle))
    print("Nine uniform tests pass. Minimum squared-distance slack for "
          f"distinct types involving movable sites is {F(slack, D*D)}.")
    print("Independent shifts through 1/40000, density 577/16384.")


if __name__ == "__main__":
    verify()
