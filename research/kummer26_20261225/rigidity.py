"""First-order strict local optimality of Kummer's packing for any fixed supercell.
Requires the 26D verifier's dependencies plus python-flint (tested with 0.9.0).
"""

from collections import defaultdict
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx, fmpz_mat
import sympy as sp
import verify as K

HERE = Path(__file__).resolve().parent
ctx.prec = 160


def ball(pair):
    """A guaranteed interval containing the parameter from verify.py."""
    x, y = pair
    s = 10**25
    k = int(sp.floor(s * x))
    assert k <= s * x <= s * y <= k + 1
    return arb(k, 1) / s


params = [ball(b) for b in K.bounds]
h = params[-1]
# Horizontal parity and the specific lateral same-site contact family.
assert np.all((K.H - K.H[0]) % 2 == 0) and K.H[0, 0] == 1
assert np.array_equal(K.L[8, :, 0], [8] + [0] * 23 + [8, 0])
assert not np.any(K.L[8, :, 1:])
assert np.array_equal(K.L[9, 24:, :], [[-8, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 4]])
edges = defaultdict(list)
slopes = {}
extra_forms = set()


def read(path):
    out = []
    for item in json.loads((HERE / path).read_text()):
        assert len(item) == 28 and all(type(x) is int and abs(x) < 10000 for x in item)
        i, j, s, t, *b = item
        assert 0 <= i <= j < 8 and abs(t) <= 1 and abs(s) <= 3
        coeff = np.zeros(10, dtype=np.int64)
        coeff[j] += 1
        coeff[i] -= 1
        coeff[8:] = s, t
        z = np.einsum("i,ijk->jk", coeff, K.L)
        z[:24, 0] += 2 * (K.H @ b)
        # Keep integer products safely below the signed 64-bit limit.
        assert abs(z).max() <= 10**7
        form = tuple((z.T @ z).ravel())
        if form not in K.contact_types:
            extra_forms.add(form)
        v = [sum(int(a) * p for a, p in zip(row, params) if a) / arb(2) for row in z]
        if i != j:
            assert not v[25].contains(0)
            slope = 1000 * v[24] / v[25]
            key = round(float(slope))
            assert abs(slope - key) < arb(1) / 2
            slopes[i, j, s, t] = key
            edges[i, j, s, t].append(b)
        out.append((item, coeff.tolist(), v))
    return out


stress = read("stress.json")
strip = read("strip0.json")
assert len(stress) == 533 and len(strip) == 182
for form in sorted(extra_forms):
    p = sp.Matrix(K.params)
    distance = (p.T * sp.Matrix(7, 7, form) * p)[0] / 4
    num, den = sp.fraction(
        sp.cancel(sp.together(sp.cancel(sp.expand(distance - 32)).subs(K.a, K.ca)))
    )
    assert sp.rem(num, K.F.as_expr(), K.l) == 0 and sp.gcd(den, K.F.as_expr(), K.l) == 1
print("All witness rows are exact contacts.")

# Use one coordinate per diagonal of the symmetric horizontal strain, twice
# the off-diagonal entry for each other coordinate. The final two periods
# have free corrections except for the first period's last coordinate.
pairs = list(combinations_with_replacement(range(24), 2))
free = [(i, j) for i in range(1, 10) for j in range(26) if (i, j) != (8, 25)]


def gradient(coeff, v):
    return [v[i] * v[j] for i, j in pairs] + [
        coeff[i] * v[j] if coeff[i] else 0 for i, j in free
    ]


A = arb_mat([gradient(coeff, v) for item, coeff, v in stress])
rhs = [int(i == j) for i, j in pairs] + [0] * len(free)
rhs[300 + free.index((8, 24))] = arb(1) / 4
rhs[300 + free.index((9, 25))] = 1 / (2 * h)


def nonsingular(M):
    # A numerically proposed inverse is only a witness. The residual
    # test with rigorous balls proves full rank independently.
    n = M.nrows()
    assert n == M.ncols()
    eye = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    Y = M.solve(eye, algorithm="approx")
    R = eye - Y * M
    assert all(sum(abs(R[i, j]) for j in range(n)) < 1 for i in range(n))


nonsingular(A)
weights = A.transpose().solve(arb_mat(533, 1, rhs), algorithm="precond")
assert all(x > arb(7) / 10**6 for x in weights.entries())
print("533 independent contact derivatives, every multiplier > 7/10^6.")

# The two remaining rank tests concern characters trivial on the first
# 25 periods. A t=0 strip fixes relative shifts. Contacts with t=-1
# then constrain any common translation of the strip.
assert all(item[3] == 0 for item, _, _ in strip)
nonsingular(
    arb_mat(
        [[c[i] * v[j] for i in range(1, 8) for j in range(26)] for _, c, v in strip]
    )
)
cross = arb_mat([v for item, _, v in stress if item[3] == -1])
nonsingular(cross.transpose() * cross)
print("Strip rank 182, crossing directions span dimension 26.")

# At site 0, compare edges with identical endpoint type and identical
# last two generator indices. Horizontal labels are coefficients in H.
groups = defaultdict(list)
for e, labs in edges.items():
    if e[0] == 0:
        groups[slopes[e]].extend(
            [list(map(int, np.subtract(b, labs[0]))) for b in labs[1:]]
        )
assert len(groups) == 11
root_basis = 4 * (sp.eye(24) + sp.ones(24, 1) * sp.eye(24)[23, :])
root_labels = root_basis * sp.Matrix(K.H).inv().T
assert all(t.is_Integer for t in root_labels)
for skip in [None, *groups]:
    rows = [b for slope, group in groups.items() if slope != skip for b in group]
    if skip is not None:
        rows.extend([[int(x) for x in row] for row in root_labels.tolist()])
    assert fmpz_mat(rows).hnf().tolist()[:24] == np.eye(24, dtype=int).tolist()
print("All twelve horizontal generation checks passed.")

# Lateral character and propagation tests.
assert (0, 4, 0, 0) in edges and (0, 4, 1, 0) in edges
known = {0}
for a, b in [(0, 4), (0, 5), (0, 6), (4, 1), (4, 2), (5, 3), (3, 7)]:
    assert a in known
    assert (
        len({slope for (i, j, _, _), slope in slopes.items() if {i, j} == {a, b}}) >= 2
    )
    known.add(b)
assert len(known) == 8
print("PASS: strict local optimum modulo rigid motion in every fixed finite supercell.")
