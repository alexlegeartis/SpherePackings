"""Finite Witt designs and the inequality for the two largest coordinates."""
from fractions import Fraction as F
from itertools import combinations

from frame import check, witt, FULL
from vertices import vertices


def geometry(blocks):
    check(len(set(blocks)) == len(blocks) == 66)
    check(all(x.bit_count() == 5 for x in blocks))
    for mask in range(2048):
        if mask.bit_count() == 4:
            check(sum(x & mask == mask for x in blocks) == 1)
        if mask.bit_count() == 3:
            triples = [(2047 ^ x) ^ mask for x in blocks if not x & mask]
            check(len(triples) == 8)
            for i in range(11):
                if mask >> i & 1:
                    continue
                through = [t for t in triples if t >> i & 1]
                check(len(through) == 3)
                check((through[0] | through[1] | through[2]).bit_count() == 7)
        if 2 <= mask.bit_count() <= 8:
            # Uniform distribution over the nearest shell.
            diff = [mask ^ x for x in blocks]
            minimum = min(map(int.bit_count, diff))
            shell = [d for d in diff if d.bit_count() == minimum]
            n = len(shell)
            counts = [sum(x >> j & 1 for x in shell) for j in range(11)]
            check(sum(max(n, 4*p) for p in counts) < 16*n)


def free():
    # Normalized derived tetrad sums. The three largest sum to <=1.
    # Their ambient ten-tuple has total <=5/2.
    rows = [[1]*3+[0]*7+[1], [1]*10+[F(5, 2)]]
    pts = vertices([10], rows)
    check(all(sum(x*x for x in p) <= 1 for p in pts))
    # For 1/3 <= T <= 11/9, the concave difference is positive.
    for t in (F(1, 3), F(11, 9)):
        check(80*t > 11*(1+t)**2)
    print(f"Free pole, {len(pts)} vertices of the norm relaxation.")


def outer():
    # Lower bounds for the largest complementary-block sum.
    forms = [
        [1]*3+[F(3, 8)]*8,
        [1]*4+[0]+[F(1, 3)]*6,
        [1]*4+[0, 1]+[0]*5,
    ]
    limits = [
        (0, F(13, 10), 0),
        (F(13, 10), F(3, 2), F(6, 5)),
        (F(3, 2), F(7, 4), F(17, 10)),
        (F(7, 4), 2, 3),
        (2, 6, None),
    ]
    counts = []
    tied = set()
    for lo, hi, factor in limits:
        # Variables are the sorted z and the scalar M-lo.
        rows = [[1]+[0]*11+[1], [0, 0, 1]+[0]*9+[F(1, 2)],
                [0]*11+[1, hi-lo]]
        rows += [row+[-1, lo] for row in forms]
        pts = vertices([11, 1], rows)
        counts.append(len(pts))
        for point in pts:
            z, m = point[:-1], point[-1]+lo
            t = sum(x*x for x in z)
            value = t+2*(z[2]+z[3])+sum(x*x for x in z[4:])
            upper = (4+t-2*m if factor is None else value + factor*(2+t-2*m))
            check(upper <= 2)
            if upper == 2:
                tied.add((z, m))
    check(tied == {((1, 1)+(0,)*9, 2)})
    check(counts == [36, 68, 84, 96, 117])
    print(f"Outer pole, vertex counts {counts}, only the binary pair ties.")


if __name__ == "__main__":
    q, o = witt()
    for mask in (0, FULL):
        blocks = [(FULL ^ x) | 1024 for x in q] + [mask ^ x for x in o]
        geometry(blocks)
    print("Both orientations give the required Witt designs and rounding bounds.")
    free()
    outer()
