"""Exact finite part of the 12-coordinate glide and planar estimates."""
from fractions import Fraction as F
from itertools import combinations


def check(ok):
    if not ok:
        raise ArithmeticError("failed glide certificate")


def neighborhood():
    # Lower bound on the size of the closed 1-neighborhood in the 7-cube.
    v = [0, 1]
    for d in range(7):
        n = 2**d
        v = [min(max(v[i], k-i) + max(v[k-i], i)
                 for i in range(max(k-n, 0), min(n, k)+1))
             for k in range(2*n+1)]
    pairs = [(s+min(s, 144-s, 128-v[t]), t+min(t, 144-t, 128-v[s]))
             for s in range(129) for t in range(129-s)]
    return max(map(sum, pairs)), max(map(min, pairs))


def solve(a, b):
    # Nonsingular square system with integer coefficients.
    rows = [list(map(F, r)) + [F(y)] for r, y in zip(a, b)]
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(len(rows)):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [r[-1] for r in rows]


def envelope(bounds, total=0):
    # Introduce one variable for the lower envelope of the linear forms.
    # A vertex on k simplex rays needs k tight constraints in addition
    # to the equation that the barycentric weights sum to one.
    best = -1
    maximizers = set()
    constraints = [([sum(i > 12-j for i in form) for j in range(13)], -1, 0)
                   for form in bounds]
    if total:
        constraints.append((list(range(13)), 0, total))
    for k in range(1, len(constraints)+1):
        for support in combinations(range(13), k):
            for sub in combinations(constraints, k):
                a = [[1]*k+[0]] + [[v[j] for j in support]+[u] for v, u, _ in sub]
                sol = solve(a, [1]+[z for _, _, z in sub])
                if sol is None or min(sol[:-1]) < 0:
                    continue
                x = tuple(sum(w for j, w in zip(support, sol) if j >= 12-i)
                          for i in range(12))
                if sum(x) < total:
                    continue
                p = min(sum(x[i-1] for i in form) for form in bounds)
                if sol[-1] != p:
                    continue
                value = p+sum((F(1)-t)**2 for t in x)/4
                if value > best:
                    best, maximizers = value, set()
                if value == best:
                    maximizers.add(x)
    return best, maximizers


def angles():
    # In units of A0 = sqrt(3)/4, the required ratio is at most 27/25.
    m, c = F(27, 25), F(7, 20)
    check(1-3*m*m/4 > c*c)
    check(1+m*m-2*m*c < F(17, 12))
    check(1+F(8, 5)**2-2*F(8, 5)*c < 2*(1+c))
    check(F(8, 5)**2 * 2*(1+c) > 3*F(33, 25)**2)
    # Slope in units of angle / pi on [pi/3, pi/2].
    check(4 > 3*(1 + F(12, 25)/6)**2)
    check(m + 3*(m-1) == F(33, 25))


if __name__ == "__main__":
    check(neighborhood() == (188, 93))
    small = (1, 8, 9)
    for alternative in [(1, 2, 3, 4, 5), (1, 4, 5, 12)]:
        check(envelope((small, alternative))[0] == 3)
    heavy = ((11, 12), (3, 4, 5), (1, 2, 3, 12))
    check(envelope(heavy) == (3, {(0,)*12}))
    check(envelope(heavy, 4)[0] == F(31, 12))
    angles()
    print("PASS 13-16D. Prefix bounds 188, 93. Glide bounds 3 and 31/12.")
    print("Planar weighted cap 800/(3 sqrt(3)), tetrahedron cap 512.")
