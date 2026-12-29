"""Rigidity of an 18D six-coset packing for every fixed finite supercell."""
from itertools import combinations, product
from math import gcd
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("18D certificate failed")


def shell():
    # Same cyclic Golay convention as ../leech_18d_motifs_20261126.
    words = []
    for i in range(4096):
        w = 0
        for j in range(12):
            if (i >> j) & 1:
                w ^= 0xae3 << j
        words.append(w | ((w.bit_count() & 1) << 23))
    check(len(set(words)) == 4096)
    check(min(w.bit_count() for w in words if w) == 8)
    for i,j in combinations(range(24),2):
        for a,b in product((-4,4),repeat=2):
            x = [0]*24
            x[i],x[j] = a,b
            yield x
    for w in words:
        if w.bit_count() == 8:
            loc = [j for j in range(24) if w >> j & 1]
            for signs in range(256):
                if signs.bit_count() % 2:
                    continue
                x = [0]*24
                for j,i in enumerate(loc):
                    x[i] = -2 if signs >> j & 1 else 2
                yield x
    for w in words:
        x = [-1 if w >> i & 1 else 1 for i in range(24)]
        for i in range(24):
            y = x.copy()
            y[i] *= -3
            yield y


def determinant(matrix):
    # Fraction-free elimination with unbounded Python integers.
    a = matrix.tolist()
    n = len(a)
    sign, prev = 1,1
    for i in range(n-1):
        if not a[i][i]:
            k = next((j for j in range(i+1,n) if a[j][i]), None)
            if k is None:
                return 0
            a[i],a[k] = a[k],a[i]
            sign *= -1
        for j in range(i+1,n):
            for h in range(i+1,n):
                num = a[i][i]*a[j][h] - a[j][i]*a[i][h]
                check(num % prev == 0)
                a[j][h] = num // prev
        prev = a[i][i]
    return sign*a[-1][-1]


P = 1009
GENERATORS = [3959,2380,99,4131,4770,589,1040,3606,4787,323,
              2771,231,5924,1390,5460,693,2952,4925,2960,2497]


def pivots(matrix):
    a = matrix % P
    indices = []
    for j in range(a.shape[1]):
        r = len(indices)
        options = np.flatnonzero(a[r:,j])
        if not len(options):
            continue
        i = r+options[0]
        a[[i,r]] = a[[r,i]]
        a[r] = a[r]*pow(int(a[r,j]),-1,P) % P
        a[r+1:] = (a[r+1:] - a[r+1:,j,None]*a[r]) % P
        indices.append(j)
        if len(indices) == len(a):
            break
    return indices


def inverse(matrix):
    n = len(matrix)
    a = np.column_stack((matrix % P, np.eye(n,dtype=np.int64)))
    for j in range(n):
        i = j+np.flatnonzero(a[j:,j])[0]
        a[[i,j]] = a[[j,i]]
        a[j] = a[j]*pow(int(a[j,j]),-1,P) % P
        v = a[:,j].copy()
        v[j] = 0
        a = (a-v[:,None]*a[j]) % P
    out = a[:,n:]
    check(np.array_equal(matrix @ out % P, np.eye(n,dtype=np.int64)))
    return out


def packing():
    v = np.array(list(shell()),np.int64)
    check(v.shape == (196560,24))
    check(np.all((v*v).sum(1) == 32))
    b = v[[0,130945,95754,166231,111192,81858]]
    check(np.all((v @ b.T) % 8 == 0))
    u = v @ b.T // 8
    g = b @ b.T // 8
    check(determinant(g) == 243)
    # J is three times the Gram inverse. The product test is exact.
    j = np.rint(3*np.linalg.inv(g)).astype(np.int64)
    check(np.array_equal(g @ j,3*np.eye(6,dtype=np.int64)))
    label_ids = ((u @ j) % 3) @ (3**np.arange(6))
    check(len(np.unique(label_ids)) == 243)
    roots = v[(u == 0).all(1)]
    check(len(roots) == 6480)
    index_sq = 0
    for ids in combinations(GENERATORS,18):
        w = roots[list(ids)]
        index_sq = gcd(index_sq,determinant(w @ w.T // 8))
        if index_sq == 243:
            break
    check(index_sq == 243)
    chart = pivots(roots)
    check(len(chart) == 18)
    labels = np.array([[0,0,0,0,0,0],[-1,0,0,1,1,0],[-1,0,0,1,0,1],
                       [-1,0,1,1,0,0],[-1,1,0,1,0,0],[-1,0,0,1,0,0]])
    contacts = {}
    l,r = np.triu_indices(18)
    for i,h in combinations(range(6),2):
        z = labels[i]-labels[h]
        check(z @ j @ z == 2)
        m = 3*v[(u == z).all(1)] - z @ j @ b
        check(len(m) == 1458 and np.all(m @ b.T == 0))
        check(np.all((m*m).sum(1) == 240) and np.all(m.sum(0) == 0))
        # Equal eigenvalues on the normal complement.
        proj24 = 24*np.eye(24,dtype=np.int64) - b.T @ j @ b
        check(np.array_equal(24*18*(m.T @ m), 1458*240*proj24))
        x = m[:,chart]
        check(len(pivots(np.column_stack((x[:,l]*x[:,r],x)).T)) == 189)
        contacts[i,h] = m
    print("PASS 18D. Primitive period, index test, all 15 contact shells and ranks.")
    return roots,chart,contacts


def characters(roots, chart, contacts):
    for k in GENERATORS:
        d = roots[k]
        direction = 3*d[chart]
        # Contact coordinates have an extra factor of 3.
        def pairs(m, v):
            x = m[m @ v == 48]
            check(len(x) == 45)
            # Subtracting v preserves the Leech shell and the normal.
            return x[:,chart], (x-3*v)[:,chart]

        # In a triangle at least one pair has the same choice of conjugation.
        # For this pair one of two lattice differences summing to d supplies
        # a last independent equation, whichever endpoint vanishes.
        for edge in [(0,1),(0,2),(1,2)]:
            m = contacts[edge]
            t = pairs(m,d)[0]
            base = np.vstack((direction,t))
            sub = base[pivots(base.T)]
            check(len(sub) == 17)

            def extra(s):
                x,y = pairs(m,s)
                return any(all(len(pivots(np.vstack((sub,r)))) == 18 for r in (a,b))
                           for a,b in zip(x,y))

            check(any(extra(roots[j]) and extra(d-roots[j])
                      for j in np.flatnonzero(roots @ d == 16)))

        # All six sites now have one real projective direction. On three
        # edges incident to 0, each indicated contact evaluates to 0 or 1.
        t = [pairs(contacts[0,i],d)[0] for i in (1,2,3)]
        data = np.vstack((direction,*t))
        basis = data[pivots(data.T)]
        check(len(basis) == 18 and np.array_equal(basis[0],direction))
        inv = inverse(basis)
        rhs = ((np.arange(1 << 17,dtype=np.int64)[:,None] >> np.arange(17)) & 1)
        w = (rhs @ inv[:,1:].T + inv[:,0]) % P
        check(np.all(w @ direction % P == 1))
        for block in t:
            y = w @ block.T % P
            w = w[((y == 0) | (y == 1)).all(1)]
        check(not len(w))
    print("PASS 18D. All 20 generators exclude a nontrivial character.")


if __name__ == "__main__":
    characters(*packing())
