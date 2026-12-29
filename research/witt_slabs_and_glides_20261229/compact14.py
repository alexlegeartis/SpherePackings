"""A 200-translate 14D packing. Regenerate or check the MIT-style TOML."""
import argparse
from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import combinations, product
from pathlib import Path
import tomllib

# Representatives with top bit zero, from entry 154 (one-based) of
# Östergård--Baicheva--Kolev's 144_4.txt. The other words are complements.
HALF_CODE = [
    0, 63, 99, 108, 156, 166, 177, 250, 270, 297, 306, 343,
    344, 389, 411, 450, 495, 500, 525, 538, 582, 633, 643, 720,
    735, 741, 785, 807, 843, 864, 894, 918, 938, 957, 972, 1011,
    1061, 1080, 1115, 1142, 1195, 1223, 1248, 1277, 1283, 1309, 1348, 1386,
    1393, 1424, 1452, 1463, 1481, 1502, 1559, 1570, 1601, 1628, 1668, 1689,
    1726, 1738, 1800, 1844, 1851, 1874, 1901, 1935, 1953, 2005, 2022, 2040,
]
CODE = HALF_CODE + [x ^ 4095 for x in HALF_CODE]
TOML = Path(__file__).with_name('compact14.toml')


def check(ok):
    if not ok:
        raise ArithmeticError("failed compact 14D certificate")


def syndrome(x):
    z = 0
    for bit in range(12):
        if x >> bit & 1:
            z ^= 16 + bit
    return z


def bits(x):
    return [(x >> j) & 1 for j in range(12)]


def layer(m, n):
    t = (m-n) % 3
    shift = (9*(m % 2)) ^ (5*(n % 2))
    if t == 0:
        return True, sorted(x ^ shift for x in CODE)
    z = syndrome(shift) ^ (31 if t == 2 else 0)
    return False, [x for x in range(4096) if syndrome(x) == z]


def contacts():
    # A mixed pair has a unique closest horizontal translate. An integral
    # pair at Hamming distance d has 2**d closest translates.
    check(len(set(CODE)) == 144)
    check(min((x ^ y).bit_count() for x, y in combinations(CODE, 2)) == 4)
    check({t for t in CODE if all(x ^ t in CODE for x in CODE)} == {0, 4095})
    counts = Counter()
    for m in (0, 1, -1):
        half, a = layer(m, 0)
        check(len(a) == (144 if half else 128))
        check({x ^ 4095 for x in a} == set(a))
        degree = {x: 24 for x in a}
        # m^2+mn+n^2 >= 3/4 max(m^2,n^2).
        for i, j in product(range(-2, 3), repeat=2):
            q = i*i+i*j+j*j
            if q > 4:
                continue
            other, b = layer(m+i, j)
            if half != other:
                check(q >= 1)
                if q == 1:
                    for x in a:
                        degree[x] += len(b)
            else:
                for x in a:
                    for y in b:
                        d = (x ^ y).bit_count()
                        if d == q == 0:
                            continue
                        check(d+q >= 4)
                        if d+q == 4:
                            degree[x] += 1 << d
        counts.update(degree[x] for x in a if x < 2048)
    check(sum(counts.values()) == 200 and max(counts) == 1544)
    return dict(sorted(counts.items()))


def dot(x, y):
    return (sum(a*b for a, b in zip(x, y)) +
            F(x[12]*y[13]+x[13]*y[12], 2))


BASIS = [[2*int(i == j) for j in range(14)] for i in range(11)] + [
    [1]*12+[0, 0], bits(12)+[1, 1], bits(5)+[2, -1]]


def data():
    gram = [[2*dot(x, y) for y in BASIS] for x in BASIS]
    reps = []
    for m in (0, 1, -1):
        half, row = layer(m, 0)
        for word in row:
            if word >= 2048:
                continue
            u = v = F(m, 3)
            h = [b+F(half, 2)-u*r-v*s
                 for b, r, s in zip(bits(word), BASIS[12], BASIS[13])]
            coords = [(x-h[11])/2 for x in h[:11]]+[h[11], u, v]
            reps.append([x % 1 for x in coords])
    return gram, reps


def make_toml():
    g, v = data()
    def array(a, fn):
        return '[' + ',\n'.join('[' + ','.join(map(fn, r)) + ']' for r in a) + ']'
    return ('[dimension_14.compact]\n'
            'name = "Compact triangular packing with 200 translates"\n'
            'dimension = 14\nnumber_of_translates = 200\n'
            'squared_center_density = "625/442368"\n'
            'maximum_number_of_contacts = 1544\n\n'
            'gram_matrix = ' + array(g, str) +
            '\n\ntranslation_vectors = ' + array(v, lambda x: f'"{x}"') + '\n')


def determinant(matrix):
    a = [list(map(F, row)) for row in matrix]
    ans = 1
    for i, row in enumerate(a):
        check(row[i] > 0)
        ans *= row[i]
        for j in range(i+1, len(a)):
            t = a[j][i]/row[i]
            a[j] = [x-t*y for x, y in zip(a[j], row)]
    return ans


def verify_file():
    record = tomllib.loads(TOML.read_text())['dimension_14']['compact']
    g = record['gram_matrix']
    check(g == [[2*dot(x, y) for y in BASIS] for x in BASIS])
    check(record['dimension'] == 14 and record['maximum_number_of_contacts'] == 1544)
    # Decode the file via the physical basis and reduce the normal lattice
    # to the three specified representatives. Include both complement lifts.
    seen = set()
    for v in record['translation_vectors']:
        check(len(v) == 14)
        p = [sum(F(t)*x for t, x in zip(v, col)) for col in zip(*BASIS)]
        m, n = p[12:]
        check(m.denominator == n.denominator == 1)
        level = (0, 1, -1)[int(m-n) % 3]
        a, b = (m-level+2*n)/3, (m-level-n)/3
        check(a.denominator == b.denominator == 1)
        h = [x-a*r-b*s-F(level == 0, 2)
             for x, r, s in zip(p[:12], BASIS[12], BASIS[13])]
        check(all(x.denominator == 1 for x in h))
        word = sum(int(x % 2) << j for j, x in enumerate(h))
        seen.update([(level, word), (level, word ^ 4095)])
    check(seen == {(m, w) for m in (0, 1, -1) for w in layer(m, 0)[1]})
    check(len(record['translation_vectors']) == record['number_of_translates'] == 200)
    check(2**14*200**2/determinant(g) == F(record['squared_center_density']) == F(625, 442368))


def catalog(path):
    raw = Path(path).read_bytes()
    print("Catalogue SHA256", hashlib.sha256(raw).hexdigest())
    entries = iter(map(int, raw.split()))
    check((next(entries), next(entries)) == (1041, 12))
    distribution, floors = Counter(), Counter()
    for i in range(1041):
        check(next(entries) == 144)
        w = {next(entries) for _ in range(144)}
        check(len(w) == 144 and min(w) >= 0 and max(w) < 4096)
        check(all((x ^ y).bit_count() >= 4 for x, y in combinations(w, 2)))
        if i == 153:
            check(w == set(CODE))
        base = min(w)
        ker = {t ^ base for t in w if all(x ^ t ^ base in w for x in w)}
        check(ker <= {0, 4095})
        distribution[len(ker)] += 1
        floors[min(sum((x ^ y).bit_count() == 4 for y in w) for x in w)] += 1
    check(next(entries, None) is None)
    check(distribution == {1: 1024, 2: 17})
    check(floors == {35: 887, 41: 107, 42: 44, 43: 3})
    print("PASS 13D. Minimum weight-four neighbor counts:", dict(floors))
    print("PASS 1041 entries. Translation kernel sizes:", dict(distribution))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--catalog')
    args = parser.parse_args()
    if args.write:
        TOML.write_text(make_toml())
    verify_file()
    print("PASS 14D. 200 translates. Density squared 625/442368.")
    print("Contact distribution:", contacts())
    if args.catalog:
        catalog(args.catalog)
