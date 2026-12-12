"""Generate an outward enclosure for the two orthogonal halves of MW80."""
from pathlib import Path
import json
from hashlib import sha256
from io import BytesIO
from math import isqrt
from tarfile import open as taropen

import numpy as np
from flint import fmpz_mat as Z, fmpq as Q, fmpq_mat as Matrix, nmod_mat as Mod

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / 'mw80_half_coset_81_20261123' / 'verification.tar.gz'
S, D = 2**19, 2**12
SCALE = S*S*D


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def geometry():
    with taropen(ARCHIVE, 'r:gz') as archive:
        raw = archive.extractfile('geometry.npz').read()
    check(sha256(raw).hexdigest() == '6560208bad0f0c612be3f74fa076946044c3c89920ed9ec61c3e17295f0f80d3',
          'parent coordinates')
    return Z(np.load(BytesIO(raw), allow_pickle=False)['G'].tolist())


def identities():
    data = json.loads((HERE / 'basis.json').read_text())
    g = geometry()
    bases = [Z(data[k]) for k in ('plus', 'minus')]
    P, M = bases
    check(g.det() == 41**12, 'parent determinant')
    check(P*g*M.transpose() == Z(40,40), 'orthogonal subspaces')
    check(abs(Z(P.tolist()+M.tolist()).det()) == 2**40, 'index of direct sum')
    for b in bases:
        check(Mod(b.tolist(),2).rank() == 40, 'parity injection')
    check(Mod(P.tolist()+M.tolist(),2).rank() == 40, 'identical parity images')
    return data, g, bases


def transition(a,b):
    # For every coefficient row x in the first lattice, find the parity
    # of the unique row y in the other lattice that gives x*a = y*b mod 2.
    A, B = (Mod(m.tolist(),2) for m in (a,b))
    piv = [next(i for i,x in enumerate(r) if x) for r in B.rref()[0].tolist()]
    def select(m):
        return Mod([[int(row[i]) for i in piv] for row in m.tolist()],2)
    T = select(A)*select(B).inv()
    check(T*B == A, 'transfer matrix')
    return [sum(int(bit)<<j for j,bit in enumerate(row)) for row in T.tolist()]


def nearest(x):
    return int((x+Q(1,2)).floor())


def decompose(g, b, delta):
    h = Matrix(b*g*b.transpose())
    inv = h.inv()
    c = (2*delta*g*b.transpose()*inv).tolist()[0]
    # Reduce the physical shift by a period, preserving coefficient parity.
    c = [x-2*nearest(x/2) for x in c]
    L = [[Q(int(i == j)) for j in range(40)] for i in range(40)]
    diag = []
    for i in range(40):
        d = h[i,i] - sum(L[i][k]**2 * diag[k] for k in range(i))
        check(Q(1,2) <= d <= 32, 'LDL pivot')
        diag.append(d)
        for j in range(i+1,40):
            L[j][i] = (h[j,i]-sum(L[j][k]*L[i][k]*diag[k] for k in range(i)))/d
    check(Matrix(L)*Matrix([[d if i==j else 0 for j in range(40)]
                            for i,d in enumerate(diag)])*Matrix(L).transpose() == h, 'LDL factorization')
    # For q <= 46, Cauchy gives |x_j + c_j|^2 <= 46 inv[j,j].
    bound = [isqrt(int((46*inv[j,j]).floor()))+1 for j in range(40)]
    check(max(bound) <= 127 and max(map(abs,c)) <= 1, 'coordinate box')
    mu = [[nearest(S*L[i][j]) if j<i else 0 for j in range(40)] for i in range(40)]
    init = [nearest(S*sum(c[i]*L[i][j] for i in range(j,40))) for j in range(40)]
    # At most half a unit of rounding error for the intercept and for each
    # coefficient multiplying x_i. The leading coefficient is exact.
    err = [(2+sum(bound[j+1:]))//2 for j in range(40)]
    d = [int((x*D).floor()) for x in diag]
    check(all(abs(a) <= S//2 for row in mu for a in row), 'size reduction')
    check(max(map(abs,init)) < 32*S and max(err) < 16384, 'center limits')
    return [d,err,init,*mu]


def prepare(path, delta, threshold):
    _,g,bases = identities()
    check(0 < threshold < Q(23,2), 'target range')
    with Path(path).open('w') as stream:
        print(int((4*threshold*SCALE).floor()),file=stream)
        for i,b in enumerate(bases):
            print(*transition(b,bases[1-i]),file=stream)
            for row in decompose(g,b,delta):
                print(*row,file=stream)
