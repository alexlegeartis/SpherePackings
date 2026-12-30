"""Verify the finite horizontal trials using only integral witnesses."""
from fractions import Fraction as Q
import importlib.util
from itertools import combinations, product
import json
from math import sqrt
import numpy as np

from bounds import HERE, GOAL, general, det


def load(relative):
    spec = importlib.util.spec_from_file_location('parent', HERE.parent / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def gram(g):
    return np.array([[int(v) for v in row] for row in g.tolist()], dtype=object)


def p48():
    rng = np.random.default_rng(20261230)
    samples = np.vstack([np.column_stack([np.full(320,d),rng.integers(0,d,(320,5))])
                         for d in (5,6,7,8,9,10,11,12,13,16,19,23,29,31,37,41)])
    reduced = samples[np.gcd.reduce(samples,axis=1)==1]
    expected = np.unique(reduced,axis=0)
    assert (len(reduced),len(expected)) == (5071,5048)
    with np.load(HERE/'p48.npz',allow_pickle=False) as archive:
        assert np.array_equal(expected,archive['samples'])
        assert archive['points'].dtype == np.int16
        points = archive['points'].astype(object)
        assert points.shape == (5048,48)
    module = load('p48n_hurwitz_20261122/verify.py')
    g = gram(module.catalogue_gram())
    data = json.loads((module.HERE/'results.json').read_text())
    p = np.array(data['rows'][-1]['half_coset_numerators_in_catalogue_basis'],dtype=object)
    assert p.shape == (5,48)
    d = 2*expected[:,0].astype(object)
    w = expected[:,1:].astype(object) @ p - d[:,None]*points
    upper = [Q(int(t),int(b)**2) for t,b in zip(np.sum((w@g)*w,axis=1),d)]
    print('P48n',len(upper),'maximum witness',max(upper))
    assert max(upper) == Q(86,25) < (2-Q(29,200))**2


def patterns():
    edge = (4,0)
    a,b = edge
    orbit = set()
    while (a,b) not in orbit:
        orbit.add((a,b))
        a,b = (25*a+19*b)%41,(25*a+25*b)%41
    def link(x,y):
        return tuple((i-j)%41 for i,j in zip(x,y)) in orbit
    shared = [x for x in sorted(orbit) if link(x,edge)]
    labels = [[(0,0),edge,x,y] for x,y in combinations(shared,2) if link(x,y)]
    assert (len(orbit),len(shared),len(labels)) == (48,8,10)
    return np.array(labels)


def mw80():
    g = load('mw80_tilt_20261212/prepare.py').geometry()
    assert g.det() == 41**12
    assert {int(x.q) for row in g.inv().tolist() for x in row} == {1,41}
    g = gram(g)
    with np.load(HERE/'t83.npz',allow_pickle=False) as archive:
        labels = patterns()
        assert np.array_equal(labels,archive['labels'])
        assert all(archive[key].dtype == np.int64 for key in ('phase','tilt','points'))
        phase,tilt,points = (archive[key].astype(object) for key in ('phase','tilt','points'))
    assert phase.shape == tilt.shape == (30,3,80) and points.shape == (30,6,80)
    a = phase[0,0]*pow(4,-1,41)%41
    b = (phase[0,1]-2*a)*pow(2,-1,41)%41
    assert any((x*y1-y*x1)%41 for (x,y),(x1,y1) in combinations(zip(a,b),2))
    assert np.array_equal(phase, np.tile((labels[:,1:] @ np.array([a,b]))%41,(3,1,1)))
    scale = 10**9
    den = 41*scale
    edges = list(combinations(range(4),2))
    diff = np.diff(np.eye(4,dtype=int)[np.array(edges)],axis=1)[:,0,1:].astype(object)
    limit = Q(7,2)**83 / 41**12 / general[83]
    dets, short = [], {}
    boxes = {Q(0): [], Q(3,1000): []}
    def determinant(q):
        h = [[0]*4 for _ in range(4)]
        for (i,j),v in zip(edges, q):
            h[i][j] = h[j][i] = v
        H = [[(h[0][i]+h[0][j]-h[i][j])/2 for j in range(1,4)] for i in range(1,4)]
        assert all(det([r[:j] for r in H[:j]]) > 0 for j in (1,2,3))
        return det(H)

    for trial,(c,t,p) in enumerate(zip(phase,tilt,points)):
        for i in range(3):
            z = np.ones(3,dtype=object)
            z[i] = -1
            if np.all((z @ c)%41 == 0):
                r = z @ t
                upper = Q(r @ g @ r,den**2) + 2*Q(37,10)
                assert upper < 14
                short[trial] = upper
        v = diff @ (scale*c+t) - den*p
        upper = [Q(q,den**2) for q in np.sum((v@g)*v,axis=1)]
        assert max(upper) < Q(13,4)**2
        dets.append(determinant([14-q for q in upper]))
        for radius, results in boxes.items():
            increase = 4*Q(13,4)*radius + 4*radius**2
            hi = Q(6) if not radius else Q(23,4)
            lower = [14-q-increase for q in upper]
            assert max(lower) < hi
            results.extend(determinant(row) for row in product(*[(x,hi) for x in lower]))
    assert len(short)==18 and len({i%10 for i in short})==6
    print('Parallelograms',sorted({i%10 for i in short}),
          'worst short squared length at h=3.7',float(max(short.values())))
    print('MW80',len(dets),'shifts, minimum determinant bound',float(min(dets)),
          'at trial',dets.index(min(dets)))
    print('83D required determinant below',float(limit/GOAL),
          'upper ratio for nonobtuse tetrahedra',sqrt(limit/min(dets)))
    assert min(dets) > limit
    for radius, results in boxes.items():
        print('shift radius',radius,'corners',len(results),'minimum',float(min(results)),
              'upper ratio',sqrt(limit/min(results)))
        assert len(results) == 30*64 and min(results) > limit


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    p48()
    mw80()
