"""Exact vertex test for the vertical four-dimensional Gram determinant."""
from fractions import Fraction as F
from itertools import combinations

import numpy as np
from sympy import Matrix

EDGES = list(combinations(range(4), 2))
CUTS = range(1, 8)
Z = np.vstack((np.eye(6, dtype=np.int64),
               [[((i >> a) ^ (i >> b)) & 1 for a, b in EDGES] for i in CUTS]))
TARGET = F(27, 32)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def bases():
    """Enumerate all nonsingular sets of six active inequalities."""
    matrices = []
    for rows in combinations(range(13), 6):
        a = Matrix(Z[list(rows)].tolist())
        if a.det(method="domain-ge") == 0:
            continue
        b = 8 * a.inv()
        check(all(x.is_Integer and abs(x) <= 64 for x in b), "inverse denominator")
        w = np.zeros((6, 13), dtype=np.int64)
        w[:, rows] = np.array(b.tolist(), dtype=np.int64)
        check(np.array_equal(w @ Z, 8 * np.eye(6, dtype=int)), "basis")
        matrices.append(w)
    return np.array(matrices)


def floors():
    # 3, 5 and 6 are the two-against-two cuts. Two distinct such cuts
    # cross, so the third one need not be the sum or difference.
    for mask in range(128):
        small = {i for i in CUTS if mask & (1 << (i-1))}
        large = {i ^ j for i, j in combinations(small, 2)
                 if not {i, j} <= {3, 5, 6}}
        if small.isdisjoint(large):
            yield [0 if i in small else 2 if i in large else 1 for i in CUTS]


def rhs(a, indices):
    bounds = [2-a if a <= 1 else 2-1/a, F(7,4)-a/4-1/(16*a), 3-a-1/(4*a)]
    v = [48*bounds[i] for i in indices]
    check(all(x.denominator == 1 and 0 < x <= 96 for x in v), "floor denominator")
    return np.array([0]*6 + list(map(int,v)), dtype=np.int64)


def determinant(a, p):
    # The leading 3 by 3 principal minor of the weighted graph Laplacian.
    x, y, z, u, v, w = p
    A, B, C = x+y+z, x+u+v, y+u+w
    return a * (A*B*C - A*u*u - B*y*y - C*x*x - 2*x*y*u)


def vertices(W, indices, left, right):
    f0, f1 = rhs(left, indices), rhs(right, indices)
    # x0, x1 are scaled by 8 * 48. All dot products here are bounded
    # by 13 * 64 * 96 * 6, including the basis and conorm products.
    x0, x1 = W @ f0, W @ f1
    s0, s1 = x0 @ Z.T - 8*f0, x1 @ Z.T - 8*f1
    # Intersect every line of active constraints with all 13 halfspaces.
    for i in np.flatnonzero((np.maximum(s0, s1) >= 0).all(axis=1)):
        lo, hi = F(0), F(1)
        for t, u in zip(s0[i].tolist(), s1[i].tolist()):
            if t < 0:
                lo = max(lo, F(-t, u-t))
            elif u < 0:
                hi = min(hi, F(t, t-u))
        if lo > hi:
            continue
        for r in {lo, hi}:
            a = left + r*(right-left)
            p = [(x+r*(y-x))/(8*48) for x,y in zip(x0[i].tolist(), x1[i].tolist())]
            yield determinant(a,p), a


def prove():
    W = bases()
    patterns = list(floors())
    minimum = None
    for left,right in [(F(1,2),F(1)), (F(1),F(3,2))]:
        for pattern in patterns:
            best, a = min(vertices(W, pattern, left, right))
            if minimum is None or best < minimum:
                minimum = best
            check(best >= TARGET, f"determinant {best} at {a}, floors {pattern}")
    check(minimum == TARGET, "sharpness")
    # At minimum 7 the two squared density ratios are strictly below 1.
    fallback = F(3,4)**6
    check(fallback*F(3,2)**4 > TARGET, "long minimum")
    check(81*F(7,8)**39 < 1 and TARGET*F(16,7)**4*F(7,8)**39 < fallback,
          "rescaling endpoints")
    print(f"PASS, {len(patterns)} cut patterns, {len(W)} active bases, "
          f"sharp vertical Gram determinant {minimum}")


if __name__ == "__main__":
    prove()
