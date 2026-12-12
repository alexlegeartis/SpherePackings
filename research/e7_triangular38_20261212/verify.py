"""Rebuild the 38D triangular lift and check every short-vector class."""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import isqrt, lcm
from pathlib import Path

import numpy as np
from sympy import Matrix

HERE = Path(__file__).resolve().parent
SLOPES = [0, 1, 14, 15, 22]
COLUMNS = [1, 7, 8, 27, 38, 44, 82]
# Each pair gives a fractional mask in the five blocks, then an integral syndrome.
LIFTS = [([82, 82, 82, 82, 82], 3036),
         ([60, 82, 1, 111, 41], 2054),
         ([104, 6, 85, 59, 125], 4715)]
VERTICAL4 = np.array([[2, 0, 0], [0, 6, 3], [0, 3, 6]], dtype=np.int64)
G = 2*np.eye(7, dtype=np.int64)
for i, j in [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6)]:
    G[i, j] = G[j, i] = -1


def check(ok, message):
    if not ok:
        raise ValueError(message)


def bits(x):
    return [(x >> j) & 1 for j in range(7)]


def phase(x):
    y = 0
    for bit, column in zip(bits(x), COLUMNS):
        if bit:
            y ^= column
    return y


def multiply(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x *= 2
        if x & 64:
            x ^= 67
        y //= 2
    return z


def tag(i, x):
    return (x & 63) | (multiply(SLOPES[i], x & 63) << 6) | ((x >> 6) << 12)


INVERSE = {phase(x): x for x in range(128)}
check(len(INVERSE) == 128, "phase map")


def syndrome(v):
    s = 0
    for i, block in enumerate(v.reshape(5, 7)):
        a = sum((int(t) & 1) << j for j, t in enumerate(block))
        s ^= tag(i, INVERSE[a])
    return s


def shifts():
    rows = []
    for masks, s in LIFTS:
        x, y = s & 63, (s >> 6) & 63
        p = [phase((x ^ y) | ((s >> 12) << 6)), phase(y), 0, 0, 0]
        rep = np.array([bits(a) for a in p], dtype=np.int64)
        check(syndrome(rep) == s, "syndrome lift")
        rows.append(np.array([bits(a) for a in masks]) + 2*rep)
    return np.stack(rows)


def basis(a):
    # The certificate rows are (twice the horizontal coordinates, vertical labels).
    data = json.loads((HERE / "basis.json").read_text())
    check(len(data) == 38 and all(len(row) == 38 for row in data), "basis shape")
    check(all(type(x) is int and abs(x) <= 128 for row in data for x in row), "basis entries")
    b = np.array(data, dtype=np.int64)
    x, y = b[:, :35], b[:, 35:]
    sub = x - y @ a.reshape(3, 35)
    check(not (sub % 2).any() and all(syndrome(v // 2) == 0 for v in sub),
          "basis membership")
    check(abs(Matrix(data).det(method="domain-ge")) == 2**(35+13), "basis index")
    q = x @ np.kron(np.eye(5, dtype=np.int64), G) @ x.T + y @ VERTICAL4 @ y.T
    det = int(Matrix(q.tolist()).det(method="domain-ge"))
    check(det == 4**38 * 27 * 2**26, "Gram determinant")
    return q, det // 4**38


def local_minima():
    # Enumerate the E7 ellipsoid through squared norm 32 with integer budgets.
    gram = Matrix(G.tolist())
    lower, diagonal = gram.LDLdecomposition(hermitian=False)
    check(gram.det() == 2 and gram == lower*diagonal*lower.T, "E7 determinant")
    check(all(d > 0 for d in diagonal.diagonal()), "E7 positivity")
    rows = []
    weights = []
    for i in range(7):
        den = lcm(*(int(lower[j, i].q) for j in range(i, 7)))
        rows.append([int(lower[j, i]*den) for j in range(i, 7)])
        weights.append(diagonal[i, i] / den**2)
    scale = lcm(*(int(x.q) for x in weights))
    weights = [int(x*scale) for x in weights]
    costs = [99] * 4**7
    counts = [0] * 4**7
    v = [0] * 7
    zero_shell = 0

    def visit(i, budget, key):
        nonlocal zero_shell
        if i < 0:
            check(budget >= 0 and budget % scale == 0, "integer leaf")
            value = 32 - budget // scale
            if key == 0 and value:
                check(value == 32, "minimum of 4 E7")
                zero_shell += 1
            if value < costs[key]:
                costs[key], counts[key] = value, 0
            if value == costs[key]:
                counts[key] += 1
            return
        a = rows[i][0]
        b = sum(x*y for x, y in zip(rows[i][1:], v[i+1:]))
        w = weights[i]
        h = isqrt(budget // w)
        for t in range(-((h+b)//a), (h-b)//a+1):
            v[i] = t
            visit(i-1, budget-w*(a*t+b)**2, key | ((t & 3) << (2*i)))

    visit(6, 32*scale, 0)
    check(max(costs) == 24 and zero_shell == 126 and min(counts) >= 1, "local tables")
    return np.array(costs, dtype=np.int16), np.array(counts, dtype=np.int64), zero_shell


def block_costs(a, costs, counts, zero_shell):
    """Minimize over all five parity labels with total syndrome zero."""
    ids = np.arange(8192, dtype=np.int32)
    indices = [np.array([tag(j, t) for t in range(128)])[:, None] ^ ids
               for j in range(5)]
    twice = np.array([sum(b << (2*i+1) for i, b in enumerate(bits(phase(t))))
                      for t in range(128)], dtype=np.int32)

    def horizontal(z, omit_first=None):
        d = np.full(8192, 1000, dtype=np.int16)
        d[0] = 0
        count = np.zeros(8192, dtype=np.int64)
        count[0] = 1
        for i, row in enumerate(z):
            if omit_first is not None and i < omit_first:
                continue
            idx = indices[i]
            raw = sum((int(b) & 3) << (2*j) for j, b in enumerate(row))
            key = raw ^ twice
            if i == omit_first:
                # The first nonzero label is here. Earlier blocks all have label zero.
                idx, key = idx[1:], key[1:]
            candidate = d[idx] + costs[key, None]
            d = candidate.min(axis=0)
            check(int(count.max())*int(counts[key].sum()) < 2**63, "count range")
            multiplicities = count[idx] * counts[key, None]
            count = np.where(candidate == d, multiplicities, 0).sum(axis=0)
        return int(d[0]), int(count[0])

    # The all-zero tuple gives the origin and 5 copies of the 4 E7 shell.
    h0 = 5*zero_shell
    for j in range(5):
        d, c = horizontal(np.zeros((5, 7), dtype=int), j)
        check(d >= 32, "short horizontal vector")
        if d == 32:
            h0 += c
    table = []
    for r in product(range(4), repeat=3):
        z = sum(x*y for x, y in zip(r, a))
        d, count = horizontal(z)
        table.append((d, count))
    check(table[0] == (0, 1), "origin")
    return table, h0


def verify(a, det):
    check(int(Matrix(VERTICAL4.tolist()).det()) == 54, "normal Gram determinant")
    costs, counts, zero_shell = local_minima()
    table, h0 = block_costs(a, costs, counts, zero_shell)
    contacts = [0]*64
    contacts[0] = h0
    # 2i^2 + 6(j^2+jk+k^2) >= 2i^2 + 3(j^2+k^2).
    checked = 0
    for i, j, k in product(range(-4, 5), range(-3, 4), range(-3, 4)):
        v = 2*i*i + 6*(j*j+j*k+k*k)
        b = np.array([i, j, k], dtype=np.int64)
        check(b @ VERTICAL4 @ b == v, "normal norm")
        if not 0 < v <= 32:
            continue
        r = 16*(i % 4) + 4*(j % 4) + k % 4
        d, c = table[r]
        check(d+v >= 32, f"short vector in layer {(i, j, k)}")
        if d+v == 32:
            contacts[r] += c
        checked += 1
    density = Fraction(2**38, det)
    check(density == Fraction(4096, 27) > 128, "density")
    check(h0 > 0 and sum(contacts) == 476900, "contact counts")
    return {
        "status": "PASS", "kind": "explicit lattice", "dimension": 38,
        "method": "Triangular layers over five E7 blocks",
        "minimum_squared": 8, "gram_determinant": det,
        "center_density": "64/(3*sqrt(3))", "center_density_squared": str(density),
        "preceding_center_density_squared": "128",
        "cohn_center_density_squared": str(Fraction(3**31, 25*2**38)),
        "kissing_number": sum(contacts), "nonzero_layers_checked": checked,
        "contacts_by_residue": contacts,
        "horizontal_minima_times_4": [d for d, c in table]
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gram", action="store_true", help="print the integer Gram matrix of minimum 32")
    parser.add_argument("--write", action="store_true", help="regenerate results.json")
    args = parser.parse_args()
    shifts2 = shifts()
    q, det = basis(shifts2)
    if args.gram:
        print(json.dumps(q.tolist()))
    else:
        results = verify(shifts2, det)
        path = HERE / "results.json"
        if args.write:
            path.write_text(json.dumps(results, indent=2) + "\n")
        check(results == json.loads(path.read_text()), "stored results")
        print("PASS 38D, minimum 8, determinant", det,
              "contacts", results["kissing_number"], "center density", results["center_density"])
