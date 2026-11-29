#!/usr/bin/env python3
"""Exact replay on the pinned public MW92 parent. Requires NumPy and SymPy."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json, sys
import numpy as np
from sympy import Matrix, eye, zeros

here = Path(__file__).resolve().parent
parent = Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent/'mw92_sections_20261115'/'parent_certificate.npz'
witness = Path(sys.argv[2]) if len(sys.argv) > 2 else here/'witness.json'
x = json.loads(witness.read_text())
assert sha256(parent.read_bytes()).hexdigest() == x['parent_sha256']
with np.load(parent, allow_pickle=False) as f:
    A = f['G']
assert A.shape == (92, 92) and A.dtype.kind == 'i'
G = Matrix(A.tolist())
assert G == G.T and G.det(method='domain-ge') == 47**14
J = 47*G.inv(method='DM')
assert all(z.is_Integer for z in J) and G*J == 47*eye(92)
B = Matrix(x['B'])
assert B.shape == (5, 92)
cols = x['unit_minor_columns_zero_based']
U = B[:, cols]
assert U.det() == -1
right = zeros(92,5)
for i, col in enumerate(cols):
    right[col, :] = U.inv()[i,:]
assert B*right == eye(5)
free = [i for i in range(92) if i not in cols]
ker = eye(92)[:, free] - right*B[:, free]
assert B*ker == zeros(5,87) and all(z.is_Integer for z in ker)
assert abs(ker.row_join(right).det(method='domain-ge')) == 1
K = B*J*B.T
assert K.tolist() == x['K'] and K.det() == int(x['det_K'])
H = 47*K.inv()
D = int(K.det())*47**9
assert (ker.T*G*ker).det(method='domain-ge') == D == int(x['period_gram_det'])
S = [Matrix(v) for v in x['labels']]
assert len(S) == 6 and len({tuple(v) for v in S}) == 6
norm = lambda a: Q(str((a.T*H*a)[0]))
pairs = [(i,j,norm(S[i]-S[j])) for i,j in combinations(range(6),2)]
assert len(pairs) == 15 and all(0 < b < 16 for _,_,b in pairs)
beta = max(b for _,_,b in pairs)
assert beta == Q(x['beta'])
worst = {(i,j) for i,j,b in pairs if b == beta}
assert worst == {(1,4),(2,5)}
seen = set()
for row in x['max_label_roots']:
    v = Matrix(row)
    assert (v.T*G*v)[0] == 16
    h = B*v
    seen.update((i,j) for i,j in worst if h in [S[i]-S[j],S[j]-S[i]])
assert seen == worst
assert all(0 < norm(2*S[1]-s) < 16 for s in S)
mn = 16-beta
assert mn == Q(x['min_squared'])
d2 = 36*(mn/4)**87/D
old = 36*((16-Q(x['previous_beta']))/4)**87/int(x['previous_period_gram_det'])
ratio2 = d2/old
assert Q('1.0702233817241')**2 < ratio2 < Q('1.0702233817242')**2
def atan(q, terms):
    return sum((Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(terms)), Q())
pi_low = 16*atan(5,60)-4*atan(239,61)
pi_high = 16*atan(5,61)-4*atan(239,60)
vol = lambda pi: Q(4**44*factorial(44),factorial(88))*pi**43
floor = Q(x['occupied_floor'])
assert floor**2 < d2*vol(pi_low)**2
with localcontext() as ctx:
    ctx.prec = 65
    o = d2*vol(pi_low)**2
    print('center density', (Decimal(d2.numerator)/Decimal(d2.denominator)).sqrt())
    print('occupied density', (Decimal(o.numerator)/Decimal(o.denominator)).sqrt())
print('PASS 87D exact minimum', mn, 'period Gram determinant', D, '6 motifs, nonlattice')
