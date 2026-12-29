"""Projections of 11-bit layers with individual half-grid translations."""
from itertools import combinations, combinations_with_replacement, product
from math import comb

# A(n,3) = A(n+1,4). Used only as upper bounds.
D3 = {4: 2, 5: 4, 6: 8, 7: 16, 8: 20, 9: 40, 10: 72, 11: 144}


def check(ok):
    if not ok:
        raise ArithmeticError("failed triangular certificate")


def neighborhoods():
    v = [[0, 1]]
    for d in range(7):
        n = 1 << d
        prev = v[-1]
        v.append([min(max(prev[i], k-i) + max(prev[k-i], i)
                      for i in range(max(k-n, 0), min(n, k)+1))
                  for k in range(2*n+1)])
    return v


def two_groups(v):
    # Keys count occupied prefixes. Each value lists nondominated upper
    # bounds on the two word counts. The current prefix dimension is d.
    prev = {(0, 0): [(0, 0)], (1, 0): [(2, 0)], (0, 1): [(0, 2)]}
    limits = []
    for d in range(1, 8):
        n, k = 1 << d, D3[d+4]
        pool = {}
        for (s, t), left in prev.items():
            for (u, w), right in prev.items():
                if s+w > n//2 or t+u > n//2:
                    continue
                if s+u+v[d][t+w] > n or t+w+v[d][s+u] > n:
                    continue
                choices = pool.setdefault((s+u, t+w), set())
                for a, b in left:
                    for e, f in right:
                        choices.add((min(k, a+e), min(k, b+f)))
        prev = {}
        for key, choices in pool.items():
            high = -1
            prev[key] = []
            for a, b in sorted(choices, reverse=True):
                if b > high:
                    prev[key].append((a, b))
                    high = b
        limits.append(max(a+b for row in prev.values() for a, b in row))
    return limits


def case488(repeated):
    # The third mask has distance eight to both of the first two.
    x, y = [20 if repeated == i else 16 for i in (0, 1)]
    z = 8 if repeated == 2 else 4
    pair = 86 if repeated in (0, 1) else 64
    return max(min(pair, x*(4-s)+y*(4-t)) + min(72, z*s*t)
               for s, t in product(range(5), repeat=2))


def replay():
    v = neighborhoods()
    check(two_groups(v) == [4, 8, 16, 22, 44, 86, 172])
    check(max(min(72, 2*i)+min(72, 2*(64-v[6][i])) for i in range(65)) == 88)

    # Count coordinates on which exactly one of three masks differs.
    types = {tuple(sorted((i+j, i+k, j+k)))
             for i, j, k in combinations_with_replacement(range(12), 3)
             if i+j+k <= 11 and {i+j, i+k, j+k} <= {4, 8}}
    check(types == {(4, 4, 4), (4, 4, 8), (4, 8, 8)})
    check(case488(None) == 80)
    check([case488(i) for i in range(3)] == [94, 94, 104])
    # Distinct masks on the three vertices, at most one repeated.
    triple = {(4, 4, 4): 32*4, (4, 4, 8): 8*16, (4, 8, 8): 2*80}
    repeated = {(4, 4, 4): max(144+72, 19*4+13*8),
                (4, 4, 8): 8*22, (4, 8, 8): 2*104}
    check(max(triple.values()) == 160)
    count = triangle = tetrahedron = 0

    def cap(sites):
        # Normalize the first mask to zero in each coordinate. Every
        # tetrahedron is inspected, including all its three-site faces.
        masks = list(dict.fromkeys(sites))
        pairs = [(x, y, (x ^ y).bit_count()) for x, y in combinations(sites, 2)]
        if len(masks) == 1:
            return 144
        if len(sites) == 4 and len(masks) == 2 and sites.count(sites[0]) in (1, 3):
            return 144+72
        for x, y, h in pairs:
            if h in (0, 4, 8):
                continue
            if len(sites) == 3:
                return 88+72
            others = list(sites)
            others.remove(x)
            others.remove(y)
            if others[0] != others[1]:
                return 88+128
        if any(h not in (0, 4, 8) for _, _, h in pairs):
            # Every irregular pair has an equal opposite pair.
            check(len(masks) == 3)
            z = next(x for x in masks if sites.count(x) == 2)
            check(all((x ^ z).bit_count() in (4, 8) for x in masks if x != z))
            return 172+88//2
        if len(masks) == 2:
            return 172 if (masks[0] ^ masks[1]).bit_count() == 4 else 8*20
        if len(masks) == 3:
            key = tuple(sorted((x ^ y).bit_count() for x, y in combinations(masks, 2)))
            return (triple if len(sites) == 3 else repeated)[key]
        return sum(cap(face) for face in combinations(sites, 3))//3

    for marks in combinations_with_replacement(range(8), 11):
        sites = [0]+[sum((x >> i & 1) << j for j, x in enumerate(marks))
                     for i in range(3)]
        count += 1
        triangle = max(triangle, *(cap(t) for t in combinations(sites, 3)))
        tetrahedron = max(tetrahedron, cap(sites))
    check((triangle, tetrahedron) == (172, 216))
    check(count == comb(18, 7))
    # Average weight times normal site intensity is compared at radius 1.
    check(4*triangle**2 < 27*72**2)
    check(2*(tetrahedron*3)**2*3 < (4*400)**2)
    print("PASS 11 horizontal coordinates. Pair recursion ends at 172.")
    print("13D triangular cap 172. 14D FCC cap 216.", count, "mask patterns.")


if __name__ == "__main__":
    replay()
