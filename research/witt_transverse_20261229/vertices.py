"""Rational vertex enumeration adapted from the earlier odd-layer estimate."""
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
