"""Integer checks for the 39-dimensional E7^4 and A11 construction."""
from collections import Counter
from fractions import Fraction, Fraction as Q
import json
from math import comb, isqrt, lcm, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SLOPES = (1, 14, 15, 22)
COLUMNS = [1, 7, 8, 27, 38, 44, 82]
SITES = 24576
TARGET2 = Q(3**32, 5*2**40)
UNIT2 = Q(2**39, 12*(2**15 * 2**11)**2) / TARGET2
CONSTANT = 10**9
LABELS = [(i, j) for i in range(7) for j in range(i % 2, 13, 2)
          if i < 6 or j <= 6]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def phase(label):
    out = 0
    for bit, m in enumerate(COLUMNS):
        if label >> bit & 1:
            out ^= m
    return out


def multiply(x, y):
    out = 0
    while y:
        if y & 1:
            out ^= x
        x <<= 1
        if x & 64:
            x ^= 67
        y >>= 1
    return out


def tag(a, t):
    x = t & 63
    return x + (multiply(a, x) << 6) + ((t >> 6) << 12)


def digits(x):
    return [(x >> j) & 1 for j in range(7)]


def pack(x):
    return sum((v & 3) << (2*i) for i, v in enumerate(x))


def tables():
    # 60 G = F^T diag(w) F.
    F = [[2,-1,-1,0,-1,0,0], [0,3,-1,0,-1,0,0], [0,0,4,-3,-2,0,0],
         [0,0,0,5,-2,0,0], [0,0,0,0,4,-5,0], [0,0,0,0,0,3,-4],
         [0,0,0,0,0,0,1]]
    w = [30,10,5,3,3,5,40]
    edges = [(0,1),(0,2),(0,4),(2,3),(4,5),(5,6)]
    for i in range(7):
        for j in range(i, 7):
            a = sum(w[k]*F[k][i]*F[k][j] for k in range(7))
            check(a == 60*(2 if i == j else -int((i,j) in edges)), "Gram")
    det = Fraction(1)
    for i, row in enumerate(F):
        det *= Fraction(w[i]*row[i]**2, 60)
    check(det == 2, "E7 determinant")
    best = [100]*16384
    v = [0]*7

    def visit(i, budget, key):
        if i < 0:
            check(budget % 60 == 0, "denominator")
            best[key] = min(best[key], 24-budget//60)
            return
        a = F[i][i]
        b = sum(F[i][j]*v[j] for j in range(i+1, 7))
        h = isqrt(budget//w[i])
        for z in range(-((h+b)//a), (h-b)//a+1):
            v[i] = z
            visit(i-1, budget-w[i]*(a*z+b)**2, key | ((z & 3) << (2*i)))

    visit(6, 24*60, 0)
    check(max(best) == 24 and min(best[1:]) == 2, "residue coverage")
    return best


def distance_table(cost, slopes):
    # Return twice the minimum squared distance, in order (mask, syndrome).
    local = np.array([[cost[2*pack(digits(phase(t))) ^ p] for t in range(128)]
                      for p in (0, pack(digits(82)))], dtype=np.int64)
    tables = [np.r_[0, np.full(8191, 200)]]
    for a in slopes:
        ix = np.array([tag(a, t) for t in range(128)])[:, None] ^ np.arange(8192)
        tables = [(z[ix] + c[:, None]).min(axis=0) for c in local for z in tables]
    d = np.array(tables)
    check(int(d.max()) == 26 and not (d % 2).any(), "horizontal depths")
    check(np.array_equal(d[1:, :4096], d[1:, 4096:]), "radical carry")
    return d//2


def bits(xs):
    return sum(1 << int(i) for i in xs)


def cliques(graph):
    # Return all vertex subsets that are cliques, once each.
    forward = [bits(np.flatnonzero(row)) >> (i+1) << (i+1)
               for i, row in enumerate(graph)]

    def extend(chosen, left):
        yield chosen
        while left:
            bit = left & -left
            left ^= bit
            i = bit.bit_length()-1
            yield from extend(chosen+[i], left & forward[i])

    return extend([], (1 << len(graph))-1)


def neighborhoods(d):
    lines = {}
    check([max(row) for row in d] ==
          [[12, 11, 10, 13, 12][m.bit_count()] for m in range(16)], "mask maxima")
    for m, slope in zip((7, 11, 13, 14), (0, 25, 24, 23)):
        idx = np.array([tag(slope, i) for i in range(128)])
        lines[m] = idx
        check(set(d[m].tolist()) == {9, 13}, "weight-three depths")
        check(d[m, 0] == d[m, 4096] == 9, "no gap two at line intersections")
        hits = np.where(d[m] == 13)[0]
        check(len(hits) == 72 and set(hits) <= set(idx), "gap-two line")
        check(np.array_equal(d[m, idx], d[7, lines[7]]), "common cross table")
        check(np.array_equal(d[0, idx], d[0, lines[7]]), "common root table")
        graph = d[0, np.bitwise_xor.outer(hits, hits)] >= 12
        sizes = Counter(map(len, cliques(graph)))
        check(np.all(graph.sum(1) == 36) and max(sizes) == 6 and sizes[6] == 672,
              "72-vertex graph")
        print("Mask", m, "slope", slope, "degree 36, clique counts", sorted(sizes.items()))

    # Six on each side of the same pivot really are possible locally.
    x = np.array([0, 1, 34, 41, 43, 45])
    off = ~np.eye(len(x), dtype=bool)
    check(np.all(d[0, np.bitwise_xor.outer(x, x)][off] == 12), "six roots")
    both = d[7, np.bitwise_xor.outer(x, x ^ 60)]
    check(np.all(both[off] == 13) and np.all(both[~off] == 9), "opposite six")
    print("Opposite sixes verified", x.tolist(), (x ^ 60).tolist())

    deep = np.where(d[0] == 12)[0]
    graph = d[0, np.bitwise_xor.outer(deep, deep)] == 12
    sizes = Counter(map(len, cliques(graph)))
    check(max(sizes) == 7, "root star exceeds eight positions")
    print("Maximum under a common mask", 1+max(sizes))

    # Search all single-mask cliques X of size six or seven in a line through 0.
    idx = lines[7]
    adj = d[0, np.bitwise_xor.outer(idx, idx)] == 12
    cross = d[7, np.bitwise_xor.outer(idx, idx)] == 13
    cand = np.where(adj[0])[0]
    hist = Counter()
    fives = 0
    for subset in cliques(adj[np.ix_(cand, cand)]):
        if len(subset) not in (4, 5, 6):
            continue
        x = [0]+cand[subset].tolist()
        misses = ~cross[x]
        if len(x) == 5:
            fives += 1
            check((~misses.any(0)).sum() == 2, "five have two common columns")
            continue
        allowed = np.where(misses.sum(0) <= 1)[0]
        hist[len(x), len(allowed)] += 1
        if len(x) == 7:
            check(len(allowed) == 0, "seven vs nonempty")
            continue
        # A miss must occupy the repeated coordinate. Two different columns
        # that miss the same row cannot both be used.
        fail = misses[:, allowed].astype(int)
        g = adj[np.ix_(allowed, allowed)] & (fail.T @ fail == 0)
        if not (fail.sum(0) == 1).all():
            check(max(map(len, cliques(g))) < 3, "six vs three, missing overlap")
    check(fives == 10080, "five-subset count")
    check(sum(v for (n, _), v in hist.items() if n == 6) == 8064, "enumeration")
    print("Opposite stars by (size, usable columns)", sorted(hist.items()))
    return lines



def walsh(a):
    step = 1
    while step < len(a):
        for start in range(0, len(a), 2*step):
            for i in range(start, start+step):
                x, y = a[i], a[i+step]
                a[i], a[i+step] = x+y, x-y
        step *= 2
    return a


def rank(values):
    order = {x: j for j, x in enumerate(sorted(set(values)))}
    return [order[x] for x in values]


def transform(colors):
    return list(zip(*(walsh([int(c == i) for c in colors])
                       for i in range(max(colors)+1))))


def profiles(depth):
    colors = rank(depth)
    for _ in range(10):
        dual = rank(transform(colors))
        p = transform(dual)
        if len(set(p)) == max(colors)+1:
            break
        colors = rank(p)
    else:
        raise ValueError("partition did not stabilize")
    sizes = Counter(dual)
    den = lcm(*sizes.values())
    check(p[0] == tuple(sizes[i] for i in range(len(sizes))), "character counts")
    facts = [(h, tuple(v*(den//sizes[i]) for i, v in enumerate(row)))
             for h, row in sorted(set(zip(depth, p)))]
    return den, facts


def cosine(r, unit):
    # Enclose 4*unit*cos(pi*r/12) using rational bounds on three square roots.
    b = min(r % 24, (-r) % 24)
    if b > 6:
        lo, hi = cosine(12-b, unit)
        return -hi, -lo
    a, d, f = (isqrt(j*unit*unit) for j in (2, 3, 6))
    return [(4*unit, 4*unit), (f+a, f+a+2), (2*d, 2*d+2), (2*a, 2*a+2),
            (2*unit, 2*unit), (f-a-1, f-a+1), (0, 0)][b]


def vertical():
    unit = 10**20
    den = lcm(*(comb(12, i) for i in range(7)))
    table = []
    size = 0
    for k, w in LABELS:
        v = 12*(w+2*max(k-w, 0))-k*k
        size += comb(12, w)*(1 if k == 0 or k == w == 6 else 2)
        row = []
        for i, r in LABELS:
            p = sum((-1)**j * comb(w, j) * comb(12-w, i-j) for j in range(i+1))
            p *= den//comb(12, i)
            a, b = cosine(r*k, unit)
            row.append((min(a*p, b*p), max(a*p, b*p)))
        table.append((v, row))
    check(size == SITES and len(table) == 43, "vertical orbits")
    return den*4*unit, table


def certify(H, V, weights):
    hd, ht = H
    vd, vt = V
    n = len(vt)
    y = [0]*(len(ht[0][1])*n)
    for k, a in weights.items():
        check(0 <= int(k) < len(y) and isinstance(a, int) and a >= 0, "weight")
        y[int(k)] = a
    tested = 0
    for h, row in ht:
        # First sum over groups of horizontal characters.
        c = [sum(b*a for b, a in zip(row, y[j::n])) for j in range(n)]
        for v, vals in vt:
            if 6*h+v >= 96:
                high = CONSTANT*hd*vd + sum(a*(hi if a >= 0 else lo)
                                            for a, (lo, hi) in zip(c, vals))
                check(high <= 0, f"certificate failed at h={h}, 12v={v}")
                tested += 1
    check(tested > 0, "empty test")
    return (CONSTANT+sum(y))//CONSTANT, tested


def normal_patch():
    """Check all incidences used in the 51-site obstruction in doubled coordinates."""
    from itertools import combinations, permutations

    axes = list(range(6))
    triples = [frozenset(c) for c in combinations(axes, 3)]
    roots = list(permutations(axes, 2))
    p = {s: tuple(1 if k in s else -1 for k in axes) for s in triples}
    r = {(i, j): tuple(2*((k == i)-(k == j)) for k in axes) for i, j in roots}
    zero = (0,)*6

    def norm(a, b):
        return sum((x-y)**2 for x, y in zip(a, b))

    def grid(points):
        for (i, j), (k, l) in combinations(points, 2):
            check(norm(points[i, j], points[k, l]) == (8 if i == k or j == l else 16),
                  "rook graph")

    def incident(s, x):
        return norm(p[s], r[x]) == 6

    check(len(set(p.values()) | set(r.values()) | {zero}) == 51, "patch")
    for s in triples:
        check(norm(p[s], zero) == 6, "short neighbor")
        near = {x: r[x] for x in roots if incident(s, x)}
        stars = {(i, j): p[s-{i} | {j}] for i in s for j in set(axes)-s}
        check(len(near) == len(stars) == 9, "star sizes")
        grid(near)
        grid(stars)
    for s, t in combinations(triples, 2):
        check(norm(p[s], p[t]) == 4*len(s ^ t), "triple distance")
        if len(s & t) == 2:
            square = {x: r[x] for x in roots if incident(s, x) and incident(t, x)}
            check(len(square) == 4, "square")
            grid(square)
    for x in roots:
        check(norm(r[x], zero) == 8, "root norm")
        octa = [p[s] for s in triples if incident(s, x)]
        for a in octa:
            check(sorted(norm(a, b) for b in octa) == [0, 8, 8, 8, 8, 16], "octahedron")
    for x, y in combinations([(j, 0) for j in axes[1:]], 2):
        check(norm(r[x], r[y]) == 8, "root simplex")
        check(sum(incident(s, x) and incident(s, y) for s in triples) == 3,
              "root witnesses")
    print("51 sites, 20 pairs of rook grids, 90 squares, 30 octahedra verified")



def main():
    unit = isqrt(UNIT2.denominator//UNIT2.numerator)+1
    print("First strict improvement at unit scales", unit)
    d = distance_table(tables(), SLOPES)
    lines = neighborhoods(d)
    for name in ("line", "two"):
        data = d[:, lines[7]].copy()
        if name == "two":
            # Enlarge the distance profile. All mask differences of a given
            # weight now have the same test except the selected two triples.
            projected = np.arange(8192)
            projected = (projected & 63) + ((projected >> 12) << 6)
            check(np.all((projected == 0) | (d[0] <= data[0, projected])),
                  "projection for equal masks")
            for m in range(16):
                if m.bit_count() in (1, 2):
                    data[m] = d[m].max()
                if m.bit_count() == 3:
                    check(np.all(d[m] <= data[7, projected]), "projection for triples")
                    if m != 7:
                        check(np.all(data[m] == 9), "other triples")
                if m == 15:
                    check(np.all(data[m] == 12), "complement")
            data[11] = data[7]
        integer_weights = json.loads(HERE.joinpath(name+".json").read_text())
        cap, tested = certify(profiles(data.ravel().tolist()), vertical(), integer_weights)
        check(cap == {"line": 3415, "two": 5709}[name] and cap < unit, "bound")
        print(name, "profiles tested", tested, "size at most", cap)

    normal_patch()
    # Squared densities and comparisons are rational.
    full = Q(1024, 3)
    patch = full*Q(50, 51)**2
    check(patch < TARGET2 < full, "A5 comparison")
    # Each row gives the worst end of a scale interval.
    bounds = {
        "A5+": (full, [(Q(1, 2), Q(1, 6)), (Q(3, 4), Q(10, 29)),
                       (Q(4, 5), Q(1, 2)), (Q(1), Q(50, 51)), (Q(65, 64), Q(1))]),
        "D5": (Q(128), [(Q(1, 2), Q(1, 5)), (Q(3, 4), Q(3, 5)),
                        (Q(27, 32), Q(1))]),
    }
    for name, (base, rows) in bounds.items():
        worst = max(base*occ**2/s**5 for s, occ in rows)
        check(worst <= patch, "scale comparison")
        print(f"{name} for squared scale >= 1/2, cap {sqrt(worst):.11f}")
    print(f"Reference {sqrt(TARGET2):.11f}, A5 full grid {sqrt(full):.11f}")
    print(f"A5 cap {sqrt(patch):.11f}, ratio {sqrt(patch/TARGET2):.11f}")
    return d


if __name__ == "__main__":
    main()
