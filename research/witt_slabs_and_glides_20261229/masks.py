"""A four-mask calculation for 12 horizontal coordinates, Python 3.10+."""
from functools import cache
from itertools import combinations_with_replacement


def check(ok):
    if not ok:
        raise ArithmeticError("failed mask certificate")


def bits(m):
    while m:
        x = m & -m
        yield x.bit_length() - 1
        m ^= x


def path_check():
    # The 8-bit suffix code at a leaf of the path contains 0 after XOR.
    # Enumerate all such codes with at least 13 words, followed by a
    # largest compatible code at the central vertex.
    def gaps(d):
        return [sum(1 << y for y in range(256) if (x ^ y).bit_count() >= d)
                for x in range(256)]
    d4, d3 = gaps(4), gaps(3)

    def clique(pool):
        ans = 0
        while pool.bit_count() > ans:
            x = pool & -pool
            pool ^= x
            ans = max(ans, 1+clique(pool & d4[x.bit_length()-1]))
        return ans

    counts, central = [0]*17, [0]*17

    def visit(size, pool, allowed):
        if size >= 13:
            counts[size] += 1
            central[size] = max(central[size], clique(allowed))
        while size + pool.bit_count() >= 13 and pool:
            mask = pool & -pool
            pool ^= mask
            i = mask.bit_length()-1
            visit(size+1, pool & d4[i], allowed & d3[i])

    visit(1, d4[0], d3[0])
    check(counts[13:] == [16380, 3150, 450, 30])
    check(central[13:] == [4, 2, 1, 0])
    for k in range(17):
        leaf = max(x for x in range(17) if x+k <= 20
                   and (x < 13 or k <= central[x]))
        check(k+2*leaf <= 32)


NEIGHBORS = [sum(1 << (x ^ (1 << i)) for i in range(4)) for x in range(16)]


@cache
def cap(m):
    # Minimum partition cost into vertices, edges and paths on 3 vertices.
    if not m:
        return 0
    a = (m & -m).bit_length()-1
    rest = m ^ (1 << a)
    best = 16 + cap(rest)
    for b in bits(rest & NEIGHBORS[a]):
        rem = rest ^ (1 << b)
        best = min(best, 20 + cap(rem))
        for c in bits(rem & (NEIGHBORS[a] | NEIGHBORS[b])):
            best = min(best, 32 + cap(rem ^ (1 << c)))
    return best


def profile(m):
    antipodes = any(m & (1 << (15-x)) for x in bits(m))
    ball = any(not (m & ~(u | (1 << i))) for i, u in enumerate(NEIGHBORS))
    return m.bit_count(), int(bool(m))+int(antipodes), min(144, cap(m)), int(not ball)


def pairs():
    possible = set()
    for s in range(65536):
        t = 65535 ^ s
        for x in bits(s):
            t &= ~NEIGHBORS[x]
        possible.add(profile(s)+profile(t))
    return sorted(p for p in possible if not any(
        p != q and all(a <= b for a, b in zip(p, q)) for q in possible))


def vertex(a, b, c):
    n, h, k, v = zip(a, b, c)
    bounds = [h[i]*n[(i+1) % 3]*n[(i+2) % 3] for i in range(3)]
    if sum(v) <= 1:
        bounds.append(40)
    return min(*bounds, *k)


def four_masks():
    profiles = pairs()
    check(len(profiles) == 14)
    # Reverse an oriented edge by exchanging its two profiles.
    rev = [profiles.index(p[4:]+p[:4]) for p in profiles]
    side = [p[:4] for p in profiles]
    weights = [[[vertex(i, j, k) for k in side] for j in side] for i in side]
    indices = range(len(side))
    best = [0]*5
    for a, b, c in combinations_with_replacement(indices, 3):
        w0 = weights[a][b][c]
        for d in indices:
            v2 = weights[rev[b]][rev[d]]
            for e in indices:
                w1 = weights[rev[a]][d][e]
                v3 = weights[rev[c]][rev[e]]
                for f in indices:
                    w2, w3 = v2[f], v3[rev[f]]
                    n = (w0 > 0)+(w1 > 0)+(w2 > 0)+(w3 > 0)
                    best[n] = max(best[n], w0+w1+w2+w3)
    check(max(best) == 144)
    return best


if __name__ == "__main__":
    path_check()
    print("PASS 8-bit suffix enumeration and three-vertex path bound 32.")
    print("Upper bounds grouped by number of positive vertex bounds:", four_masks())
    print("PASS 12D four-mask cap 144, 13D two-level cap 288.")
