"""Verify integer Delsarte certificates and large-scale bounds in 28+11 dimensions."""
from collections import Counter
from fractions import Fraction as Q
import json
from math import comb, isqrt, lcm, sqrt
from pathlib import Path

from fcc import check, digits, pack, phase, tables, tag

MODELS = [(1, 14, 15, 22), (0, 1, 14, 15)]
SITES = 24576
TARGET2 = Q(3**32, 5*2**40)
UNIT2 = Q(2**39, 12*(2**15 * 2**11)**2) / TARGET2
LIMIT = Q(8344, 10000)
CONSTANT = 10**9
LABELS = [(i, j) for i in range(7) for j in range(i % 2, 13, 2)
          if i < 6 or j <= 6]


def horizontal(cost, slopes):
    twice = [2*pack(digits(phase(t))) for t in range(128)]
    check(len(set(twice)) == 128 and phase(64) == 82, "parity coordinates")
    out = []
    for mask in (0, pack(digits(82))):
        # Exclude the all-zero word to check the minimum in the kernel.
        block = [cost[mask ^ x] for x in twice]
        depth = [1000]*8192
        zero = 0
        for a in slopes:
            new = [1000]*8192
            for t, d in enumerate(block):
                v = tag(a, t)
                if t:
                    new[v] = min(new[v], zero+d)
                for i, c in enumerate(depth):
                    j = i ^ v
                    if c+d < new[j]:
                        new[j] = c+d
            depth = new
            zero += block[0]
        if mask == 0:
            check(depth[0] >= 32, "kernel minimum")
        depth[0] = min(depth[0], zero)
        check(all(x % 4 == 0 and x < 1000 for x in depth), "syndrome distance")
        out.extend(x//4 for x in depth)
    check(out[8192:] == [6]*8192, "shift distance")
    check(set(out) == {0, 2, 4, 6} and out.count(0) == 1, "depths")
    return out


def site_bound(depth):
    # A clique containing 0 in the graph of differences of depth 6.
    candidates = [i for i in range(8192) if depth[i] == 6]
    neighbors = [sum(1 << j for j, y in enumerate(candidates)
                     if j > i and depth[x ^ y] == 6)
                 for i, x in enumerate(candidates)]

    def exists(mask, size):
        if not size:
            return True
        while mask.bit_count() >= size:
            single = mask & -mask
            mask ^= single
            if exists(mask & neighbors[single.bit_length()-1], size-1):
                return True
        return False

    check(not exists((1 << len(candidates))-1, 8), "nine in one half")
    # Eight translates of the same-site selection have to be disjoint for t < 4.
    def extend(group, rest):
        if len(group) == 8:
            return group
        while len(group)+len(rest) >= 8:
            x = rest.pop()
            trial = extend(group+[x], [y for y in rest if depth[x ^ y] == 2])
            if trial:
                return trial
        return None

    eight = extend([0], [i for i in range(8192) if depth[i] == 2])
    check(eight and all(depth[x ^ y] == 2 for x in eight for y in eight if x != y),
          "short differences")
    print("  Eight short translates", *eight)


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


def attainable(h, v, upper):
    # Is there some t,s >= 1 with t^28 s^11 <= upper^2 and 12ht+vs >= 96?
    if 12*h+v >= 96:
        return True
    return ((h > 0 and Q(96-v, 12*h)**28 <= upper**2) or
            (v > 0 and Q(96-12*h, v)**11 <= upper**2))


def certify(H, V, weights, upper):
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
            if attainable(h, v, upper):
                high = CONSTANT*hd*vd + sum(a*(hi if a >= 0 else lo)
                                            for a, (lo, hi) in zip(c, vals))
                check(high <= 0, f"certificate failed at h={h}, 12v={v}")
                tested += 1
    check(tested > 0, "empty test")
    return (CONSTANT+sum(y))//CONSTANT, tested


def bound(size, volume2):
    ratio2 = size**2*UNIT2/volume2
    check(ratio2 < LIMIT**2, f"target comparison {sqrt(ratio2)}")
    return f"{sqrt(ratio2):.10f}"


def main():
    data = json.loads(Path(__file__).with_name("witnesses.json").read_text())
    cost = tables()
    V = vertical()
    print("Minimum motif size for a strict gain at unit scales", isqrt(UNIT2.denominator//UNIT2.numerator)+1)
    for i, slopes in enumerate(MODELS):
        d = horizontal(cost, slopes)
        print(f"Model {i}, slopes {slopes}, horizontal depth counts", sorted(Counter(d).items()))
        site_bound(d)
        H = profiles(d)
        lower = Q(1)
        for end in ("1.58", "2.12", "5.65"):
            upper = Q(end)
            m, tested = certify(H, V, data[str(i)][end], upper)
            print(f"  B up to {upper}, tests {tested}, size <= {m}, ratio {bound(m, lower**2)}")
            lower = upper
    print("Large B bounds")
    for copies, volume2 in [(1, Q("5.65")**2), (16, Q(7, 5)**28),
                            (16, Q(4, 3)**28*Q(11, 10)**11), (8, Q(4, 3)**28),
                            (2048, 2**28), (16384, 4**28)]:
        print(f"  Per site {copies}, ratio {bound(copies*SITES, volume2)}")
    print("Both models have density ratio < 0.8344 for all scales")


if __name__ == "__main__":
    main()
