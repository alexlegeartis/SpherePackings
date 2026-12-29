"""Small rational polytope checks for the odd-layer estimate."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm

from frame import check


def solve(rows, support):
    # Solve the square system on the positive coordinates. Keep the
    # elimination integral, and use fractions only in back substitution.
    n = len(support)
    a = [[row[i] for i in support] + [row[-1]] for row in rows]
    for j in range(n):
        for k in range(j, n):
            if a[k][j]:
                a[k], a[j] = a[j], a[k]
                break
        else:
            return None
        for k in range(j+1, n):
            if a[k][j]:
                s, t = a[j][j], a[k][j]
                for i in range(j+1, n+1):
                    a[k][i] = s*a[k][i]-t*a[j][i]
    x = [0]*n
    for j in reversed(range(n)):
        x[j] = (F(a[j][n])-sum(a[j][k]*x[k] for k in range(j+1, n)))/a[j][j]
        if x[j] <= 0:
            return None
    return x


def vertices(groups, inequalities):
    """Each group is decreasing and nonnegative. Input rows end in RHS."""
    n = sum(groups)
    rays = []
    start = 0
    for g in groups:
        for i in range(g):
            rays.append(range(start, start+i+1))
        start += g
    matrix = []
    for row in inequalities:
        check(len(row) == n+1)
        scale = lcm(*(F(x).denominator for x in row))
        matrix.append([int(sum(row[j] for j in r)*scale) for r in rays]
                      + [int(row[-1]*scale)])

    # For q positive ray coefficients, q independent extra rows are tight.
    result = set()
    for q in range(min(n, len(matrix))+1):
        for support in combinations(range(n), q):
            for rows in combinations(matrix, q):
                values = solve(rows, support)
                if values is None:
                    continue
                coeff = list(zip(support, values))
                if any(sum(row[i]*v for i, v in coeff) > row[-1] for row in matrix):
                    continue
                point = [F(0)]*n
                for i, v in coeff:
                    for j in rays[i]:
                        point[j] += v
                result.add(tuple(point))
    check(len(result) > 1)
    return result


def near_pole():
    # Coordinates are sorted horizontally. Moving the axial value to
    # the last slot can only reduce each of the three linear bounds.
    forms = [
        [1, 1] + [F(3, 8)]*8 + [1],
        [1, 1, 1, 0] + [F(1, 3)]*6 + [1],
        [1, 1, 1, 0, 1] + [0]*5 + [1],
    ]
    counts = []
    half = F(1, 2)
    for k in range(3):
        n = 11-k
        c = 1-k*half
        u, v = 3*c/2, 3*c/2+F(k, 4)
        for low, high, slope, offset in [
                (0, u, 0, c), (u, v, 1, -c/2), (v, 6, 2, -2*c-F(k, 4))]:
            if low == high:
                continue
            # Variables (z_1,...,z_n,H-low). Last group has size one.
            rows = [[1]+[0]*n+[half], [0]*n+[1, high-low]]
            rows += [row[k:]+[-1, low] for row in forms]
            points = vertices([n, 1], rows)
            counts.append(len(points))
            for point in points:
                z, h = point[:-1], point[-1]+low
                s = sum(x*x for x in z)
                check(s <= slope*h+offset)
                if s == slope*h+offset:
                    check((k == 2 and not any(z) and h == 0) or
                          (z == (half,)*(4-k)+(0,)*7 and h == v))
    check(counts == [53, 77, 38, 70, 60, 19, 43])
    print(f"Near-pole cost, {sum(counts)} vertices across seven polytopes.")


def one_missing():
    # Decreasing groups of 4 and 6 coordinates, one deleted tetrad.
    rows = [[1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1],
            [1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1],
            [0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1],
            [3, 3, 0, 0, 1, 1, 1, 1, 1, 1, 3]]
    points = vertices([4, 6], rows)
    check(all(sum(x*x for x in p) <= 1 for p in points))
    print(f"One missing tetrad, {len(points)} vertices, norm at most one.")


if __name__ == "__main__":
    near_pole()
    one_missing()
