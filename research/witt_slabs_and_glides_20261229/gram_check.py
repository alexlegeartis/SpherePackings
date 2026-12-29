"""Independent short-vector replay from the exported Gram matrices alone."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, lcm, prod
from pathlib import Path
import tomllib


def check(ok):
    if not ok:
        raise ArithmeticError("failed Gram certificate")


def run(r, minimum):
    n, size = r['dimension'], r['number_of_translates']
    g = [list(map(F, row)) for row in r['gram_matrix']]
    points = [list(map(F, row)) for row in r['translation_vectors']]
    check(len(points) == size and len(g) == n and all(len(v) == n for v in g+points))
    check(all(g[i][j] == g[j][i] for i in range(n) for j in range(n)))
    # Complete squares exactly. Row i contains the linear form applied to
    # coordinates i,...,n-1. Clear its denominators into the scalar weight.
    forms, weights, pivots = [], [], []
    for i in range(n):
        d = g[i][i]
        check(d > 0)
        pivots.append(d)
        row = [x/d for x in g[i]]
        k = lcm(*(x.denominator for x in row))
        weights.append(d/(k*k))
        forms.append([(j, int(k*row[j])) for j in range(i+1, n) if row[j]])
        for j in range(i+1, n):
            value = g[j][i]
            g[j] = [x-value*y for x, y in zip(g[j], row)]
        forms[i] = (k, forms[i])
    check(size**2*F(minimum, 4)**n/prod(pivots) == F(r['squared_center_density']))
    scale = lcm(*(v.denominator for p in points for v in p))
    points = [[int(x*scale) for x in p] for p in points]
    den = lcm(*(w.denominator for w in weights))
    weights = [int(w*den) for w in weights]
    bound = den*scale**2*minimum

    @lru_cache(maxsize=50000)
    def count(delta):
        coords = [0]*n
        is_self = not any(delta)

        def extend(i, remaining):
            if i < 0:
                if is_self and not any(coords):
                    return 0
                check(remaining == 0)  # A shorter nontrivial vector is fatal.
                return 1
            k, form = forms[i]
            offset = sum(a*coords[j] for j, a in form)
            radius = isqrt(remaining//weights[i])
            lo = -((radius+offset+k*delta[i])//(k*scale))
            hi = (radius-offset-k*delta[i])//(k*scale)
            total = 0
            for z in range(lo, hi+1):
                coords[i] = delta[i]+scale*z
                cost = weights[i]*(offset+k*coords[i])**2
                total += extend(i-1, remaining-cost)
            return total
        return extend(n-1, bound)

    degree = [count((0,)*n)]*size
    for i, p in enumerate(points):
        for j in range(i):
            delta = tuple((a-b) % scale for a, b in zip(p, points[j]))
            check(any(delta))
            m = count(delta)
            degree[i] += m
            degree[j] += m
    check(max(degree) > 0 and max(degree) == r['maximum_number_of_contacts'])
    return dict(sorted(Counter(degree).items()))


if __name__ == '__main__':
    for n, minimum, expected in [(13, 4, {1002: 24, 1066: 48}),
                                 (14, 8, {1464: 128, 1480: 24, 1544: 48})]:
        data = tomllib.loads(Path(__file__).with_name(f'compact{n}.toml').read_text())
        result = run(data[f'dimension_{n}']['compact'], minimum)
        check(result == expected)
        print(f"PASS Gram {n}D. Minimum squared {minimum}. Degrees {result}.")
