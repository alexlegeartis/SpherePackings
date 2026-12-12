"""Check the two periodic packings using just the Python standard library."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
EVEN = [i for i in range(64) if i.bit_count() % 2 == 0]
PAIRS = [i for i in EVEN if i.bit_count() == 2]
TAIL = [(1, -1, 0), (0, 1, -1), (0, 1, 1)]


def span(generators):
    s = [0]
    for v in generators:
        s += [w ^ v for w in s]
    return s


def quadratic(v):
    # The 32 coefficients come in 16 complementary pairs.
    return sum((v >> j) & (v >> (31 - j)) & 1 for j in range(16)) % 2


def rank(mask):
    """Rank over F2 of the six-variable alternating matrix."""
    rows = [0] * 6
    for j, pair in enumerate(PAIRS):
        if (mask >> j) & 1:
            i = pair & -pair
            k = pair ^ i
            rows[i.bit_length() - 1] |= k
            rows[k.bit_length() - 1] |= i
    pivots = {}
    for x in rows:
        while x:
            t = x & -x
            if t not in pivots:
                pivots[t] = x
                break
            x ^= pivots[t]
    return len(pivots)


def lookup(indices):
    table = [0]
    for i in indices:
        table += [x | ((1 << i) if i >= 0 else 0) for x in table]
    return table


RANK = bytes(rank(mask) for mask in range(1 << 15))


def make_chart(t):
    # Walsh on coordinates (63 xor t) puts bit t at the full subset.
    # Read the 15 degree-two coefficients when bit t is zero.
    bits = [EVEN.index(t ^ pair) for pair in PAIRS]
    slots = [bits.index(i) if i in bits else -1 for i in range(32)]
    return (1 << EVEN.index(t), *(lookup(slots[j:j+8]) for j in range(0, 32, 8)))


CHARTS = [make_chart(t) for t in EVEN]


def enough(v, goal):
    for bit, a, b, c, d in CHARTS:
        if v & bit:
            continue
        mask = a[v & 255] | b[(v >> 8) & 255] | c[(v >> 16) & 255] | d[v >> 24]
        if RANK[mask] >= goal:
            return True
    return False


def sign_change(v, pair):
    z = v
    for j, i in enumerate(EVEN):
        if i & pair == pair and (v >> j) & 1:
            z ^= 1 << EVEN.index(i ^ pair)
    return z


def check_horizontal(s):
    assert len(set(s)) == len(s) == 1024
    counts = Counter()
    for v in s[1:]:
        assert quadratic(v) == 0
        if enough(v, 6):
            counts['Walsh'] += 1
        else:
            assert any(enough(sign_change(v, pair), 6) for pair in PAIRS)
            counts['sign then Walsh'] += 1
    return dict(counts)


def color(rows, z):
    a, b, c = [sum(x*y for x, y in zip(z, col)) % 3 for col in zip(*TAIL)]
    return rows[9*a + 3*b + c]


def tail_gram(k):
    return [[sum(x*y for x, y in zip(a, b)) for b in TAIL[:k]] for a in TAIL[:k]]


def determinant(mat):
    a = [list(row) for row in mat]
    d = 1
    for i, row in enumerate(a):
        u = row[i]
        assert u > 0
        for other in a[i+1:]:
            b = other[i]
            for j in range(i+1, len(a)):
                c = other[j]*u - row[j]*b
                assert c % d == 0
                other[j] = c // d
        d = u
    return d


def check_tail(k, colors, s, checked):
    residues = list(product(range(3), repeat=k))
    palette = [color(colors, z) for z in residues]
    assert len(set(palette)) == 3**k and palette[0] == 0
    # Distinct cells have distinct horizontal translates. Vertical lattice
    # vectors of squared norm two are exactly the roots e_i +/- e_j.
    differences = {x ^ y for x, y in combinations(palette, 2)}
    new = differences - checked
    for delta in new:
        for v in s:
            assert enough(delta ^ v, 4)
    checked.update(new)
    edges = 0
    for v, w in combinations(residues, 2):
        shift = [a-b for a, b in zip(v, w)]
        xyz = [sum(x*y for x, y in zip(shift, col)) for col in zip(*TAIL)]
        if sum(x % 3 != 0 for x in xyz) != 2:
            continue
        delta = color(colors, v) ^ color(colors, w)
        assert all(quadratic(delta ^ h) == 1 for h in s)
        edges += 1
    assert 2*edges == len(palette)*(6 if k == 2 else 12)
    return palette, edges, len(differences)


def sqrt_floor(x, digits):
    return isqrt(x.numerator * 10**(2*digits) // x.denominator)


def density(n, delta_sq):
    def atan(m, count):
        return sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(count))

    # Machin's identity with lower and upper alternating-series endpoints.
    pi_lower = 16*atan(5, 28) - 4*atan(239, 9)
    unit = Q(1)
    if n % 2:
        unit = 2
    for d in range(2 + n % 2, n+1, 2):
        unit *= 2*pi_lower / d
    z = sqrt_floor(unit**2 * delta_sq, 33)
    assert 10**20 <= z < 10**21
    return str(z)[0]+'.'+str(z)[1:]+'e-13'


def row(k, colors, s, seen):
    palette, edges, pairs = check_tail(k, colors, s, seen)
    n = 64 + k
    vertical = determinant(tail_gram(k))
    assert vertical == k+1
    det = 2**76 * vertical * 9**k
    sq = Q(len(palette)**2 * 4**n, det)
    assert sq == Q(2**(2*n-76), vertical)
    previous = Q(2**54) if k == 2 else Q(229, 120)**67 / 100
    assert sq > previous
    t = sqrt_floor(sq/previous, 10) - 10**10
    return dict(dimension=n, minimum_squared=16, translates=len(palette),
                gram_determinant=str(det), closest_residue_pairs=edges,
                horizontal_differences=pairs, center_density_squared=str(sq),
                occupied_density_floor=density(n, sq),
                gain_percent_floor=f"{t//10**8}.{t%10**8:08d}")


def horizontal_basis(generators):
    """Rows are coefficients on the 64 subcube indicators in the proof."""
    r = list(generators)
    pivots = {}
    for j in range(32):
        i = len(pivots)
        h = next((h for h in range(i, len(r)) if r[h] >> j & 1), None)
        if h is None:
            continue
        r[i], r[h] = r[h], r[i]
        for k in range(len(r)):
            if k != i and r[k] >> j & 1:
                r[k] ^= r[i]
        pivots[EVEN[j]] = i
    assert len(pivots) == 10
    basis = [[0]*64 for _ in range(64)]
    for i in range(64):
        if i in pivots:
            for j, t in enumerate(EVEN):
                basis[i][t] = (r[pivots[i]] >> j) & 1
        else:
            basis[i][i] = 2 if i in EVEN else 1

    def coordinates(v):
        target = [0]*64
        for j, t in enumerate(EVEN):
            target[t] = (v >> j) & 1
        u = [Q(0)]*64
        for i in pivots:
            u[i] = Q(target[i])
        for i in EVEN:
            if i not in pivots:
                e = sum(u[t] * basis[t][i] for t in pivots)
                u[i] = (target[i] - e) / 2
        assert all(sum(u[j]*basis[j][i] for j in EVEN) == target[i] for i in EVEN)
        return u

    def ip(i, j):
        e = 3 + (i & j).bit_count() - i.bit_count()//2 - j.bit_count()//2
        assert e >= 0
        return 2**e

    a = [[sum(c*ip(i, j) for i, c in enumerate(b) if c) for j in range(64)]
         for b in basis]
    gram = [[sum(x*y for x, y in zip(w, b)) for b in basis] for w in a]
    assert determinant(gram) == 2**76 and gram[1][1] == 16
    return gram, coordinates


def export(dest, proof, data):
    dest.mkdir(parents=True, exist_ok=True)
    gram, coordinates = horizontal_basis(data['horizontal_generators'])
    for item in proof['rows']:
        n, m = item['dimension'], item['translates']
        k = n-64
        full = [v + [0]*k for v in gram]
        full += [[0]*64 + [9*x for x in row] for row in tail_gram(k)]
        assert determinant(full) == int(item['gram_determinant'])
        motif = []
        for z in product(range(3), repeat=k):
            c = coordinates(color(data['colors'], z))
            motif.append([str(x) for x in c] + [str(Q(j, 3)) for j in z])
        out = dict(gram=full, motif=motif, minimum_vector=[0, 1]+[0]*(n-2))
        (dest / f'packing-{n}-{m}.json').write_text(json.dumps(out)+'\n')


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--export', type=Path)
    opt = parser.parse_args()
    data = json.loads((HERE/'witness.json').read_text())
    assert data['even_basis_masks'] == EVEN
    g, colors = data['horizontal_generators'], data['colors']
    assert len(g) == 10 and len(colors) == 27 and all(0 <= v < 2**32 for v in g + colors)
    s = span(g)
    counts = check_horizontal(s)
    checked = set()
    rows = [row(k, colors, s, checked) for k in (2, 3)]
    result = dict(status='PASS', horizontal_classes=counts,
                  cross_classes_checked=len(checked)*len(s), rows=rows)
    path = HERE/'results.json'
    if opt.write:
        path.write_text(json.dumps(result, indent=2)+'\n')
    assert result == json.loads(path.read_text())
    if opt.export:
        export(opt.export, result, data)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
