"""Upper bounds for selected A11 levels. All certificate comparisons are integral."""
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from itertools import combinations
from math import comb, isqrt, lcm
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'mixed_neighbors39_20261229'))
from neighbors import (LABELS, SLOPES, TARGET2, UNIT2, cliques, distance_table,
                       neighborhoods, tables, vertical)
from unrestricted import ROWS, check_cycles, profiles

C = 9999990000


def cyclic_table(step):
    vd, table = vertical()
    cols = [LABELS.index((i, r)) for i in range(7) for r in range(i % 2, 12//step+1, 2)
            if i != 6 or r <= 6//step]
    return vd, [(k, w, v, [row[j] for j in cols]) for (k, w), (v, row) in zip(LABELS, table)
                if k % step == 0]


def sign_table(pair):
    # Raw words use representatives with the actual level numbers. For gap 7
    # only the distance computation requires a change of representative.
    vd = lcm(*(comb(12, i) for i in range(7)))
    gaps = [0, 3] if pair else [0, 3, 7, 4]
    out = []
    for t, gap in enumerate(gaps):
        for w in range(gap % 2, 13, 2):
            poly = [sum((-1)**s*comb(w, s)*comb(12-w, i-s) for s in range(i+1))
                    * (vd//comb(12, i)) for i in range(7)]
            if pair:
                vals = [poly[i]*(-1 if t and c else 1)
                        for c in (0, 1) for i in range(7) if not (c and i == 6)]
            else:
                vals = [p*(1, x, y, x*y)[t] for p in poly for x in (-1, 1) for y in (-1, 1)]
            k, b = (gap, w) if gap <= 6 else (12-gap, 12-w)
            out.append((k, b, 12*(b+2*max(k-b, 0))-k*k, [(v, v) for v in vals]))
    return vd, out


def cycle4(coeff, d):
    diag, *items = coeff
    rows = [r for r in ROWS if r[0] % 3 == 0]
    assert len(items) == len(rows)
    edge = dict(zip(rows, items))

    def visit(chosen, score):
        assert score >= 0
        for j in range(chosen[-1][0]+3, 12, 3):
            for m in range(16):
                value = score+diag
                for i, b in chosen:
                    k = min(j-i, 12-j+i)
                    if 6*int(d[m ^ b].max())+k*(12-k) < 96:
                        break
                    value += 2*edge[k, (m ^ b).bit_count()]
                else:
                    visit(chosen+[(j, m)], value)

    visit([(0, 0)], diag)
    return diag, edge


def opposite_profiles():
    # Order: n, P0, P3, P4, unmatched cross pairs, matched weight 3, other matched.
    for x in range(1, 13):
        for y in range(min(6, x)+1):
            if y and x > 7 or x == 7 and y >= 3:
                continue
            n = x+y
            s = comb(x, 2)+comb(y, 2)
            for a in range(y+1):
                if (x == 7 or (x == 6 and y >= 3)) and a < y:
                    continue
                if x == 5 and a < y-2:
                    continue
                cross = x*y-a
                if not y:
                    for i in range(x//2+1):
                        z = i*(x-i)
                        if x-i <= 8:
                            yield (n, s-z, 0, z, 0, 0, 0)
                        if x <= 8 and x-i <= 6:
                            yield (n, s-z, z, 0, 0, 0, 0)
                elif y == 1:
                    yield (n, s, 0, 0, cross, a, 0)
                    if a:
                        yield (n, s-x+1, x-1, 0, cross, 0, 1)
                        yield (n, s-x+1, 0, x-1, cross, 0, 1)
                elif x >= 3:
                    yield (n, s, 0, 0, cross, a, 0)
                else:
                    for p in range(s+1):
                        for q in range(s-p+1):
                            for r in range(a+1):
                                yield (n, p, q, s-p-q, cross, r, a-r)


def check_stars(coeff):
    assert len(coeff) == 7
    rows = set(opposite_profiles())
    for row in rows:
        n, p0, p3, p4, *_ = row
        assert n <= 12
        assert 14*n >= 4*(p0+p3)+p4
        assert 11*n >= 2*(p0+2*p3+p4)
        assert sum(a*b for a, b in zip(row, coeff)) >= 0
    return len(rows)


def verify(name, cert, H, d):
    hd, ht = H
    if name == 'all':
        vd, vt = cyclic_table(1)
    elif name.startswith('step'):
        vd, vt = cyclic_table(int(name[-1]))
    else:
        vd, vt = sign_table(name == 'gap3')
    n = len(vt[0][-1])
    y = [0]*(113*n)
    for i, a in cert['characters'].items():
        assert type(a) is int and a >= 0 and 0 <= int(i) < len(y)
        y[int(i)] = a
    local = cert['local']
    assert all(type(a) is int for a in local)
    ex = pivot = vacant = diag = 0
    edge = {}
    stars = [0]*7
    if name == 'all':
        diag, *items = local[:-7]
        stars = local[-7:]
        assert len(items) == len(ROWS)
        cycles = check_cycles(d, diag, items)
        edge = dict(zip(ROWS, items))
        print('Local profiles', check_stars(stars), 'cycle tests', cycles)
    elif name == 'step3':
        ex, pivot, *tail = local
        occ, cycle = tail[:len(vt)-1], tail[len(vt)-1:]
        vacant = occ[7]
        assert vt[8][:2] == (3, 3) and sum(map(abs, occ)) == vacant
        diag, edge = cycle4(cycle, d)
    elif name in ('step4', 'mixed'):
        ex, pivot = local
    elif name == 'gap3':
        ex, = local
    else:
        raise ValueError(name)
    assert min(ex, pivot, vacant) >= 0
    assert vd % 12 == 0
    tested = 0
    for h, weight, row in ht:
        c = [sum(a*b for a, b in zip(row, y[j::n])) for j in range(n)]
        for k, w, v, vals in vt:
            if 6*h+v < 96:
                continue
            high = C*hd*vd + sum(a*(hi if a >= 0 else lo) for a, (lo, hi) in zip(c, vals))
            if (k, w) == (0, 2):
                assert weight in (0, 3, 4)
                high -= ex*(1+int(weight == 3))*hd*vd
                high -= pivot*(1 if weight == 4 else 4)*hd*(vd//12)
                high += stars[{0: 1, 3: 2, 4: 3}[weight]]*hd*(vd//12)
            if (k, w) == (2, 2):
                assert vd % 24 == 0
                high += stars[4]*hd*(vd//24)
            if (k, w) == (2, 0):
                high += stars[5 if weight == 3 else 6]*hd*(vd//4)
            if edge and k == w and k:
                assert vd % comb(12, k) == 0
                high += edge[k, weight]*hd*(vd//comb(12, k))
            if (k, w) == (3, 3):
                high += vacant*hd*vd
            assert high <= 0, (name, h, weight, k, w, high)
            tested += 1
    # At most 8192 sites on the four levels. The degree of type (3,3) is 440.
    # N_33 >= 440(2M-8192), yielding C M^2 <= B M + E.
    B = C+sum(y)+66*ex+14*pivot+diag+stars[0]-880*vacant
    E = 8192*440*vacant
    cap = (B+isqrt(B*B+4*C*E))//(2*C)
    assert C*cap**2 <= B*cap+E and C*(cap+1)**2 > B*(cap+1)+E
    print(name, tested, 'profiles, upper bound', cap)
    return cap


def special(cert, H):
    """Four levels A = {0, 2}, B = {5, 9}. Keep the two diagonal sums separate."""
    hd, ht = H
    cols = [(i, s, u, v) for i in range(7) for s in (-1, 1)
            for u, v in [(1, 0), (0, 1), (1, 1), (1, -1)]]
    n = len(cols)
    y = [0]*(113*n)
    for i, a in cert['characters'].items():
        assert type(a) is int and a >= 0 and 0 <= int(i) < len(y)
        y[int(i)] = a
    vd = lcm(*(comb(12, i) for i in range(7)))
    table = {}
    # Six pair classes: internal to one A level, internal to one B level,
    # between A levels, between B levels, cross gap 3, cross gap 5.
    for a, k in enumerate([0, 0, 2, 4, 3, 5]):
        for w in range(k % 2, 13, 2):
            poly = [sum((-1)**j*comb(w, j)*comb(12-w, i-j) for j in range(i+1))
                    * (vd//comb(12, i)) for i in range(7)]
            table[k, w, a] = [
                poly[i]*(u*u, v*v, s*u*u, s*(-1)**i*v*v, s*u*v, u*v)[a]
                for i, s, u, v in cols]
    keys = sorted(key for key in table if key[:2] != (0, 0))
    local = cert['local']
    assert len(local) == 1+len(keys)+4+7 and all(type(z) is int for z in local)
    assert min(local[:-7]) >= 0
    transfer = local[0]
    occ = dict(zip(keys, local[1:]))
    weights = local[-11:-7]
    stars = local[-7:]
    check_stars(stars)
    tested = 0
    for h, weight, row in ht:
        q = [sum(a*b for a, b in zip(row, y[j::n])) for j in range(n)]
        for (k, w, a), vals in table.items():
            if 6*h+12*(w+2*max(k-w, 0))-k*k < 96:
                continue
            high = (C+occ[k, w, a])*hd*vd + sum(x*z for x, z in zip(q, vals))
            if (k, w) == (0, 2):
                high -= weights[2*a]*(1 if weight == 4 else 4)*hd*(vd//12)
                high -= weights[2*a+1]*(1+int(weight == 3))*hd*vd
                if a == 0:
                    high += stars[{0: 1, 3: 2, 4: 3}[weight]]*hd*(vd//12)
            if (k, w) == (2, 2):
                high += stars[4]*hd*(vd//12)
            if (k, w) == (2, 0):
                high += stars[5 if weight == 3 else 6]*hd*(vd//2)
            assert high <= 0, (a, k, w, h, weight, high)
            tested += 1
    diag = [C+14*weights[2*a]+66*weights[2*a+1] for a in range(2)]
    for j, (_, _, u, v) in enumerate(cols):
        diag[0] += sum(y[j::n])*u*u
        diag[1] += sum(y[j::n])*v*v
    diag[0] += stars[0]-transfer
    constant = 2048*transfer
    for (k, w, a), z in occ.items():
        term = z*comb(12, w)
        if a < 4:
            diag[a % 2] -= 2*term
            constant += 4096*term
        else:
            diag[0] -= 2*term
            diag[1] -= 2*term
            constant += 8192*term
    B = max(diag)
    bound = (B+isqrt(B*B+4*C*constant))//(2*C)
    print('Levels 0, 2, 5, 9', tested, 'profiles, upper bound', bound)
    return bound


def population(levels, goal, bound, f):
    """Solve the necessary occupancy constraints. A witness is only a list of sizes."""
    n = len(levels)
    mask = sum(1 << i for i in levels)
    if bound(mask) < goal:
        return None
    tests = [(tuple(range(n)), goal, goal)]
    for size in range(1, n):
        for ids in combinations(range(n), size):
            sub = sum(1 << levels[i] for i in ids)
            tests.append((ids, goal-bound(mask ^ sub), bound(sub)))
    near = [(i, j) for i in range(n) for j in range(n)
            if (levels[j]-levels[i]) % 12 in (1, 11)]
    assert f == sorted(f)

    def visit(lo, hi):
        while True:
            width = sum(hi)-sum(lo)
            for ids, a, b in tests:
                up = b-sum(lo[j] for j in ids)
                down = sum(hi[j] for j in ids)-a
                if min(up, down) < 0:
                    return None
                for j in ids:
                    lo[j], hi[j] = max(lo[j], hi[j]-down), min(hi[j], lo[j]+up)
                    if lo[j] > hi[j]:
                        return None
            for i, j in near:
                hi[j] = min(hi[j], 2048-f[lo[i]])
                if lo[j] > hi[j]:
                    return None
            if width == sum(hi)-sum(lo):
                break
        if not width:
            assert all(a <= sum(lo[j] for j in ids) <= b for ids, a, b in tests)
            assert all(f[lo[i]]+lo[j] <= 2048 for i, j in near)
            return tuple(lo)
        cand = [i for i, j in near if lo[i] < hi[i]] or range(n)
        i = max(cand, key=lambda j: hi[j]-lo[j])
        mid = (lo[i]+hi[i])//2
        left = hi.copy()
        left[i] = mid
        row = visit(lo.copy(), left)
        if row:
            return row
        lo[i] = mid+1
        return visit(lo, hi)

    return visit([1]*n, [2048]*n)


def remaining(bound, f, goal):
    def canonical(levels):
        return min(tuple(sorted((sign*(x-i)) % 12 for x in levels))
                   for sign in (-1, 1) for i in levels)

    for size in (5, 6):
        shapes = Counter(canonical(s) for s in combinations(range(12), size))
        survivors = {s: population(s, goal, bound, f) for s in sorted(shapes)}
        count = sum(shapes[s] for s, row in survivors.items() if row)
        print(size, 'levels, surviving shapes', sum(bool(x) for x in survivors.values()),
              'of', len(shapes), 'surviving subsets', count, 'of', sum(shapes.values()))
        assert (len(shapes), count) == ((38, 336) if size == 5 else (50, 782))
        for s, row in survivors.items():
            if not row:
                continue
            if size == 5:
                lo, hi = goal, bound(sum(1 << i for i in s))+1
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    result = population(s, mid, bound, f)
                    if result:
                        lo, row = mid, result
                    else:
                        hi = mid
                print('levels', *s, 'population bound', lo, 'formal counts', *row)
            else:
                print('levels', *s, 'necessary conditions admit counts', *row)


def supports(caps):
    # Covers by subfamilies. The cap for gaps 1 and 2 uses the matching
    # and opposite-neighborhood arguments in the accompanying note.
    rules = [((0,), 2048), ((0, 1), 2048), ((0, 2), 2048), ((0, 3), caps['gap3']),
             ((0, 3, 7), caps['mixed']), ((0, 4, 8), caps['step4']),
             ((0, 3, 6, 9), caps['step3']), ((0, 2, 5, 9), caps['special'])]
    cost = {}
    for levels, cap in rules:
        for i in range(12):
            for sign in (-1, 1):
                key = sum(1 << ((i+sign*j) % 12) for j in levels)
                cost[key] = cap

    @lru_cache(None)
    def cover(mask):
        if not mask:
            return 0
        bit = mask & -mask
        return min(cap+cover(mask & ~s) for s, cap in cost.items() if s & bit)

    goal = isqrt(101**2*UNIT2.denominator//(100**2*UNIT2.numerator))+1
    first = isqrt(UNIT2.denominator//UNIT2.numerator)+1
    assert (first, goal) == (5757, 5814)
    print('First improvement', first, 'first above 1%', goal)
    # Lower bound on the number of neighbors of m vertices of one parity in a cube.
    # Split the last coordinate. In each half take the larger of the two
    # lower bounds from internal edges and the matching across the split.
    f = [0, 1]
    for _ in range(2, 13):
        g = [4096]*(2*len(f)-1)
        for i, a in enumerate(f):
            for j, b in enumerate(f):
                g[i+j] = min(g[i+j], max(a, j)+max(b, i))
        f = g
    assert len(f) == 2049

    @lru_cache(None)
    def split(left, right, both):
        return max(min(m+left, 2048-v+right, m+2048-v+both)
                   for m, v in enumerate(f))

    @lru_cache(None)
    def strong(mask):
        bound = min(cover(mask), caps['all'])
        sites = [i for i in range(12) if mask >> i & 1]
        if len(sites) <= 1:
            return bound
        # The union and average of covers of proper subsets also give bounds.
        bound = min(bound, sum(strong(mask ^ (1 << i)) for i in sites)//(len(sites)-1))
        sub = (mask-1) & mask
        while sub:
            bound = min(bound, strong(sub)+strong(mask ^ sub))
            sub = (sub-1) & mask
        for i in sites:
            other = mask ^ (1 << i)
            near = [j for j in sites if (j-i) % 12 in (1, 2, 10, 11)]
            for j, k in combinations(near, 2):
                rest = other ^ (1 << j) ^ (1 << k)
                bound = min(bound, (strong(other)+4096+strong(rest))//2)
            j = (i+1) % 12
            if j in sites:
                bound = min(bound, split(strong(other), strong(mask ^ (1 << j)),
                                         strong(other ^ (1 << j))))
        return bound

    for r in range(1, 13):
        sets = [m for m in range(4096) if m.bit_count() == r]
        values = [strong(m) for m in sets]
        if r <= 4:
            assert max(values) <= (5677 if r < 4 else 5746)
        print(r, 'levels, maximum', max(values), 'below first improvement',
              sum(v < first for v in values), 'below +1%', sum(v < goal for v in values),
              'of', len(sets))

    remaining(strong, f, goal)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    d = distance_table(tables(), SLOPES)
    with (HERE.parents[1]/'records/chronology.csv').open() as stream:
        values = [Fraction(r['center_squared']) for r in csv.DictReader(stream)
                  if r['dimension'] == '39']
    assert values[-1] == TARGET2
    lines = neighborhoods(d)
    ix = np.bitwise_xor.outer(lines[7], lines[7])
    common = d[7, ix] == 13
    graph = d[0, ix] == 12
    possible = np.flatnonzero(graph[0])
    counts = Counter()
    for part in cliques(graph[np.ix_(possible, possible)]):
        if len(part) == 5:
            misses = (~common[[0]+possible[part].tolist()]).sum(axis=0)
            counts[int(sum(misses == 0)), int(sum(misses == 1))] += 1
    assert counts == {(2, 0): 2016, (0, 12): 6048}
    print('Six-clique common columns, no miss and one miss', sorted(counts.items()))
    x, y = [0, 1, 34, 41, 43, 4129], [17, 4113]
    assert all(d[0, a ^ b] == 12 for side in (x, y) for a, b in combinations(side, 2))
    assert all(d[7, a ^ b] == 13 for a in x for b in y)
    print('Disjoint six and two verified')
    H = profiles(d)
    data = json.loads((HERE/'weights.json').read_text())
    caps = {name: verify(name, data[name], H, d) for name in ('gap3', 'mixed', 'step4', 'step3', 'all')}
    assert caps == dict(gap3=3698, mixed=5433, step4=4554, step3=5677, all=6977)
    caps['special'] = special(data['special'], H)
    assert caps['special'] == 5649
    supports(caps)
