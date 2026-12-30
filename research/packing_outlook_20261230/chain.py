"""A single nested packing attaining the reference densities from 53D to 67D."""
import csv
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BW = HERE.parent / "bw64_layers_20261212"
sys.path.insert(0, str(BW))
from section import gram, parent, restrict
from verify import (EVEN, check_horizontal, check_tail, color, determinant,
                    enough, quadratic, span, tail_gram)

G = json.loads((BW / "section-55.json").read_text())["generators"]
ROOTS = [
    [4, 0, 0, 0, 0, 0, 0, 0],
    [-2, 2, 2, 2, 0, 0, 0, 0],
    [0, -4, 0, 0, 0, 0, 0, 0],
    [0, 0, -4, 0, 0, 0, 0, 0],
    [0, 2, 0, -2, 2, 0, 2, 0],
    [-2, 0, 0, -2, -2, 0, 0, 2],
    [0, 0, 0, 0, 0, 0, -4, 0],
    [0, 0, 0, 0, -2, 2, 2, -2],
]
EXTRA = [([8, 9], 1), ([8, 9], -1), ([10, 11], 1)]
DET = [1, 2, 3, 4, 4, 4, 3, 2, 1, 1, 1, 1]
COLORS = [
    0, 1211106080, 3674388274, 4127372774, 170061003, 4229978412,
    3021124768, 192169, 3674233244, 754997740, 1980760863, 1527775706,
    2083712991, 4230133641, 4229956124, 3844257549, 2318578841, 2804941787,
    1108537318, 320865003, 3357717977, 872606948, 320887251, 3508558834,
    419607828, 1863511335, 3020970503,
]


def kernel(basis, normal):
    """Integer kernel of a single functional, by unimodular operations."""
    mid = [row[:] for row in basis]
    values = [sum(x*y for x, y in zip(row, normal)) for row in mid]
    while True:
        j = min((i for i, t in enumerate(values) if t), key=lambda i: abs(values[i]))
        p = mid.pop(j)
        d = values.pop(j)
        for i, t in enumerate(values):
            m = t // d
            if m:
                mid[i] = [x-m*y for x, y in zip(mid[i], p)]
                values[i] -= m*d
        if not any(values):
            return mid, abs(d)
        values.append(d)
        mid.append(p)


def sections(basis, base_det):
    """Verify every Gram on the way down and the common norm-16 vector."""
    witness = [8*int(j in (16, 17)) for j in range(64)]
    # Translation of the singleton row, expressed in the label-zero basis.
    zero = bit_basis()
    assert witness == [a-b for a, b in zip(zero[17], zero[1])]
    assert sum(x*x for x in witness) == 16*8 and not any(witness[:12])
    steps = []
    for k in range(12):
        if 1 <= k <= 8:
            basis, step = kernel(basis, ROOTS[k-1])
            for row in basis:
                assert all(sum(x*y for x, y in zip(row, t)) == 0 for t in ROOTS[:k])
        if k >= 9:
            basis, step = restrict(basis, *EXTRA[k-9])
        if k:
            steps.append(step)
        assert len(basis) == 64-k
        assert determinant(gram(basis)) == base_det*DET[k]
    return steps


def bit_basis(extra=None):
    """Full preimage of zero or of the span of one bit."""
    return [[(8 >> (i.bit_count()//2))*(1+(i in EVEN and i != extra))
             if x & i == x else 0 for x in range(64)] for i in range(64)]


def check_transfer():
    steps = sections(bit_basis(), 2**96)
    for extra in EVEN[:27]:
        # For an index-two overlattice every new section has the same
        # index iff the image of the next functional has unchanged gcd.
        b = bit_basis(extra)
        for k, expected in enumerate(steps):
            if k < 8:
                b, step = kernel(b, ROOTS[k])
            else:
                b, step = restrict(b, *EXTRA[k-8])
            assert step == expected
    print("GCDs for zero and the 27 individual bits", steps)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate checks are enabled.")
    with (HERE.parents[1] / "records/chronology.csv").open() as f:
        density = {int(r["dimension"]): Q(r["center_squared"]) for r in csv.DictReader(f)}
    s = span(G)
    assert len(G) == 10 and all(0 <= g < 2**27 for g in G)
    print("Horizontal checks", check_horizontal(s))
    assert [determinant(gram(ROOTS[:k])) for k in range(1, 9)] == DET[1:9]
    check_transfer()
    sections(parent(G), 2**76)
    for k, det in enumerate(DET):
        n = 64-k
        assert Q(4**n, det*2**76) == density[n]
    print("53 through 64, all 12 determinants and density squares agree")
    assert len(COLORS) == 27 and all(0 <= t < 2**32 for t in COLORS)
    checked = set()
    for k in (1, 2, 3):
        if k == 1:
            palette = [color(COLORS, (j,)) for j in range(3)]
            assert len(set(palette)) == 3 and palette[0] == 0
            edges = 3
            for i, a in enumerate(palette):
                for b in palette[:i]:
                    checked.add(a ^ b)
                    assert all(enough(a ^ b ^ v, 4) and quadratic(a ^ b ^ v) == 1 for v in s)
        else:
            palette, edges, _ = check_tail(k, COLORS, s, checked)
        n = 64+k
        assert determinant(tail_gram(k)) == k+1
        assert Q(4**n, (k+1)*2**76) == density[n]
        print(n, "cosets", len(palette), "root pairs", edges, "density square agrees")
    print("Tail differences", len(checked), "tests", len(checked)*len(s))


if __name__ == "__main__":
    main()
