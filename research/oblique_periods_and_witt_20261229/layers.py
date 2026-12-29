"""Finite ingredients for the two real-layer estimates. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations

from frame import MATCH, check, witt


def joint(n, a, b):
    """Max of min(g_a,g_b) using one-based sets of coordinates."""
    def value(x, support):
        return sum((t - (i in support))**2 for i, t in enumerate(x, 1))

    vertices = [tuple(F(i < k, 2) for i in range(n)) for k in range(n+1)]
    delta = [value(x, a) - value(x, b) for x in vertices]
    candidates = vertices.copy()
    for i, j in combinations(range(n+1), 2):
        u, v = delta[i], delta[j]
        if u*v < 0:
            candidates.append(tuple((v*x-u*y)/(v-u)
                                    for x, y in zip(vertices[i], vertices[j])))
    return max(min(value(x, a), value(x, b)) for x in candidates)


def geometric_checks():
    # Dimension of sheet, suffix length, max mismatches in suffix, max-min.
    for n, k, r, bound in [(9, 3, 1, F(83, 25)), (9, 4, 0, 3),
                           (10, 3, 1, F(32, 9)), (10, 5, 1, F(27, 8)),
                           (10, 5, 0, 3)]:
        second = set(range(1, n-k+1)) | set(range(n-r+1, n+1))
        check(joint(n, {1, n-1, n}, second) == bound)
    check(joint(10, {1, 9, 10}, {3, 4, 5, 9}) == F(19, 6))
    check(joint(10, {9, 10}, set(range(1, 6))) == F(11, 4))
    # End of each half-open interval, relevant thresholds, size cap.
    for B, intervals in [
        (20, [(F(1, 2), F(4, 5), F(83, 25), 20), (F(4, 5), 1, 3, 32)]),
        (36, [(F(5, 9), F(2, 3), F(32, 9), 40),
              (F(2, 3), F(7, 9), F(27, 8), 48),
              (F(7, 9), F(8, 9), F(19, 6), 56),
              (F(8, 9), 1, 3, 64), (1, F(10, 9), F(11, 4), 72)])
    ]:
        for left, right, score, cap in intervals:
            check(4-right**2 >= score and 2*B*left >= cap)


def cube_checks():
    # Closed one-neighborhood, split into two subcubes.
    f = [0, 1]
    for d in range(1, 6):
        half = 1 << (d-1)
        f = [min(max(f[i], k-i) + max(f[k-i], i)
                 for i in range(max(0, k-half), min(k, half)+1))
             for k in range(2*half+1)]
        if d in (3, 4):
            check(min(f[i]-i for i in range(1, half+1)) >= d)
        if d == 5:
            check(min(f[i]-i for i in range(2, half+1)) >= 8)


def examples():
    # Best's 40 words as in ../best10_rotated_layers_20261126/verify.py.
    gray = (0, 1, 3, 2)
    best = {sum(gray[int(p[(i+k) % 5])*s % 4] << (2*i) for i in range(5))
            for p in ("01112", "03110", "21310", "21132")
            for k in range(5) for s in (1, 3)}
    q, o = witt()
    shortened = set(q + MATCH + [1023] + [x | 1024 for x in o])
    for n, words, size in [(9, best, 40), (10, shortened, 72)]:
        check(len(words) == size)
        check(all(0 <= x < (2 << n) for x in words))
        check(min((x ^ y).bit_count() for x, y in combinations(words, 2)) == 4)
        check(sum(x >> n for x in words) == size//2)
        print(f"{n+1}D unit steps, {size//2} + {size//2} words, "
              f"center density {F(size, 2 << n)}")


if __name__ == "__main__":
    geometric_checks()
    cube_checks()
    examples()
    print("PASS. Seven joint maxima, cube boundaries and both examples.")
