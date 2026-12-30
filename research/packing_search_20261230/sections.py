"""Five-point simplex candidates on the 90D and 91D sections of MW92."""
from itertools import combinations
import json
from fractions import Fraction as Q

import numpy as np
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form

from bounds import cap, lat, ratio, GOAL
from scan import HERE, normals, stock


def check():
    x, z, m, _, anchors = stock()
    dual = normals.inputs()[0]
    source = HERE.parent/'lattice_lower_49_96_20261122/section_witnesses.json'
    witnesses = {row['dimension']: row for row in json.loads(source.read_text())}
    for n in (91,90):
        w = witnesses[n]
        b = np.array(w['normal_labels'],dtype=np.int64)
        assert np.array_equal(b @ dual @ b.T, w['numerator_gram'])
        assert all(np.any(np.all(x == v,axis=1)) for v in b)
        assert hermite_normal_form(Matrix(b.tolist())) == eye(len(b))
        assert lat[n] == Q(4**n,int(w['det'])) and ratio(n,4) < 4*GOAL
        limit = cap(n,4,16,47)
        radius2 = Q(182,4) if n == 91 else Q(182,3)
        print(n, 'norm below',float(limit), 'lift below',float(limit+radius2))

    # Orbit reduction on the first normal. Retain every possible second one.
    for i in anchors[:2]:
        dot = z @ x[i]
        js = np.flatnonzero((m == 182) & (dot == -91))
        assert len(js) == 2
        for ids in [[i]] + [[i,j] for j in js]:
            b = x[ids]
            n = 92-len(ids)
            assert hermite_normal_form(Matrix(b.tolist())) == eye(len(ids))
            g = Matrix((b @ dual @ b.T).tolist())
            assert g == Matrix([[182]]) or g == Matrix([[182,-91],[-91,182]])
            d = int(g.det())
            assert int(witnesses[n]['det']) == d * 47**(14-len(ids))
            adj = np.array(g.adjugate().tolist(), dtype=np.int64)
            a = z @ b.T
            assert np.max(np.abs(a)) <= 200
            t = d*m - np.sum((a @ adj)*a,axis=1)
            assert t.min() == 0
            limit = cap(n,4,16,47)*d
            ok = (t > 0) & (t <= (limit.numerator-1)//limit.denominator)
            y = np.unique(d*x[ok] - (a[ok] @ adj) @ b,axis=0)
            assert not (y @ dual @ b.T).any()
            assert len(y) == (26 if n == 91 else 0)
            tuples = 0
            for ids5 in combinations(range(len(y)),5):
                group = y[list(ids5)]
                if not group.sum(axis=0).any() and Matrix(group.tolist()).rank() == 4:
                    tuples += 1
            print(n,'parent indices',list(map(int,ids)), 'lifts',ok.sum(),
                  'projected',len(y),'full-rank zero-sum fives',tuples)
            assert tuples == 0


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    check()
