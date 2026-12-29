"""Finite Fourier inequalities and small combinatorial checks in 9D through 11D."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb
from pathlib import Path
import json

DUALS = json.loads(Path(__file__).with_name("duals.json").read_text())
COS = (2, 1, -1, -2, -1, 1)
DEPTH = (0, 2, 8, 18, 6, 14, 24)
SYMBOLS = list(product(range(6), repeat=2))


def check(ok):
    if not ok:
        raise ArithmeticError("failed sixth-period certificate")


def depth(x):
    return min(2*(a*a-a*b+b*b) for i, j in product(range(-2, 3), repeat=2)
               for a, b in [(x[0]+6*i, x[1]+6*j)])


def table():
    orbits = [[x for x in SYMBOLS if depth(x) == d] for d in DEPTH]
    check(list(map(len, orbits)) == [1, 6, 6, 3, 6, 12, 2])
    for q in orbits:
        reached = {q[0]}
        for _ in range(12):
            for x, y in list(reached):
                reached.update([((y-x) % 6, y), (x, (x-y) % 6), (-x % 6, -y % 6)])
        check(reached == set(q))
    rows = sorted({tuple(sum(COS[(u*i+v*j) % 6] for i, j in o)
                         for o in orbits) for u, v in SYMBOLS})
    check(len(rows) == 7)
    return [[F(x, 2*len(o)) for x, o in zip(row, orbits)] for row in rows]


H = table()


@cache
def sym(row, distances):
    if not row:
        return F(1)
    return sum(H[row[0]][x]*sym(row[1:], distances[:i]+distances[i+1:])
               for i, x in enumerate(distances))/len(row)


def bound(n, key, objective):
    weights = []
    nine = key.startswith("9-")
    for tag, w in DUALS[key].items():
        check(w >= 0)
        row = tuple(map(int, tag[:4 if nine else 5]))
        axial = int(tag[-1]) if nine else 0
        # A character is killed by 2 (resp. 3) when trivial on all
        # multiples of 2 (resp. 3) of the underlying group.
        order2 = axial % 3 == 0 and all(H[i][2] == 1 for i in row)
        order3 = axial % 2 == 0 and all(H[i][3] == 1 for i in row)
        floor = int((order2 and n % 2 != 0) or (order3 and n % 3 != 0))
        weights.append((row, axial, F(w, 10000000 if nine else 100000), floor))
    top = []
    for p in combinations_with_replacement(range(7), 4 if nine else 5):
        for h in range(4 if nine else 1):
            if sum(DEPTH[i] for i in p)+2*h*h < 72:
                continue
            addition = sum(w*sym(row, p)*COS[h*f % 6]/2
                           for row, f, w, _ in weights)
            top.append(objective(p, h)+addition)
    result = comb(n, 2)*max(top)+sum(w*(n-floor)/2 for _, _, w, floor in weights)
    print(n, key, result, round(float(result), 6))
    return result


def ten():
    # P counts pairs in a common ternary coset, U in distinct B cosets.
    def neg_p(p, h):
        return -int(set(p) <= {0, 6})

    slope = F(4839, 100000)

    def cost(p, h):
        return neg_p(p, h) + slope*int(bool(set(p) & {1, 2, 5}))

    check(bound(18, "18-p0", neg_p) < -16)
    check(bound(18, "18-p45", cost) - 45*slope < -18)
    print("PASS 10D. At 18 points P >= 17, and P >= 19 if U >= 45.")


def nine():
    check(bound(10, "9-anchor", lambda p,h: -int(
        p == (0, 6, 6, 6) and h == 0)) < 0)
    print("PASS 9D. At 10 points at least one (0666, 0) pair is forced.")


if __name__ == "__main__":
    nine()
    ten()
