"""Nonlinear integral phases over E6 dual. No periodicity assumption."""
from fractions import Fraction as Q
import hashlib
from itertools import combinations, product
from pathlib import Path
import runpy
import shutil
import tempfile

import numpy as np
from sympy import Matrix

from bounds import HERE, general


def projected_graph():
    # The archived HTML in git has extra trailing whitespace. Reconstruct the
    # pinned bytes in a temporary tree, leaving both inherited checks intact.
    src = HERE.parent
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for name in ('gamma72_phase_graph_20261126', 'gamma72_depth6_20261122'):
            shutil.copytree(src/name, tmp/name)
        other = Path('gamma72_root_tilt_20261122/phases.json')
        (tmp/other).parent.mkdir()
        shutil.copyfile(src/other, tmp/other)
        path = Path('novel_routes_20261113/higher_parent/neb72.html')
        (tmp/path).parent.mkdir(parents=True)
        raw = (src/path).read_bytes().rstrip() + b'\n'
        assert hashlib.sha256(raw).hexdigest() == (
            '2734b670349529e98de95af8810867077eb8d802363731b59cdb8082c582b9fa')
        (tmp/path).write_bytes(raw)
        data = runpy.run_path(str(tmp/'gamma72_phase_graph_20261126/verify.py'))
    return data['rv']


def verify_colors(rv):
    flag = np.zeros(1 << 24, dtype=bool)
    flag[rv] = True
    assert len(rv) == flag.sum() == 5850 and not flag[0]
    adj = {int(x): set(map(int, rv[flag[rv ^ x]])) for x in rv}
    two, high = {}, {}
    for x, neighbors in adj.items():
        assert len(neighbors) == 14
        pool = set.union(*(adj[v] for v in neighbors)) - {x}
        counts = {y: len(adj[y] & neighbors) for y in pool}
        two[x] = {v for v, c in counts.items() if c >= 2}
        high[x] = {v for v, c in counts.items() if c >= 3}
        assert max(counts.values()) == 4 and len(high[x]) == 2
    assert all(not high[x] & high[y] for x in adj for y in high[x])

    # The five neighbors in each exceptional star must form a clique in two.
    def cliques(available, k):
        if not k:
            yield set()
            return
        while len(available) >= k:
            i = available.pop()
            for c in cliques(available & two[i], k-1):
                yield c | {i}

    five = {x: list(cliques(set(ad), 5)) for x, ad in adj.items()}
    assert all(len(sets) == 4 for sets in five.values())
    counts = []
    for x, sets in five.items():
        for s in sets:
            viable = [i for i in s if any(
                x in t and all(adj[j] & (t-{x}) for j in s-{i})
                for t in five[i])]
            counts.append(len(viable))
    assert max(counts) == 1
    print('Five-neighbor stars', len(counts), 'maximum extendible spokes', max(counts))


FULL = (1 << 27)-1


def indices(s):
    while s:
        yield (s & -s).bit_length()-1
        s &= s-1


def mask(row):
    return sum(1 << int(i) for i in np.flatnonzero(row))


def geometry():
    c = 2*np.eye(6, dtype=np.int64)
    for i, j in [(0,1), (1,2), (2,3), (3,4), (2,5)]:
        c[i,j] = c[j,i] = -1
    assert Matrix(c).is_positive_definite and Matrix(c).det() == 3
    h = np.array((3*Matrix(c).inv()).tolist(), dtype=np.int64)
    assert np.array_equal(h @ c, 3*np.eye(6))
    assert Q(int(Matrix(h).det()), 64) == Q(243,64)
    # H/2 is the normal Gram. H-inverse has diagonal 2/3.
    x = np.array(list(product(range(-1,2), repeat=6)), dtype=np.int64)
    norms = ((x @ h)*x).sum(axis=1)
    assert min(norms[norms > 0]) == 4
    x = x[norms == 4]
    u = x[(x @ h[:,0]) % 3 == 1]
    assert len(u) == 27 and set(map(tuple, x)) == set(map(tuple, np.vstack([u,-u])))
    same = 4-u @ h @ u.T
    across = 4+u @ h @ u.T
    assert set(same.flat) == {0,3,6} and set(across.flat) == {2,5,8}
    near = list(map(mask, same == 3))
    cross = list(map(mask, across == 2))
    for i in range(27):
        assert near[i].bit_count() == 16 and cross[i].bit_count() == 10
        for j in indices(near[i]):
            common = cross[i] & cross[j]
            assert common.bit_count() == 5
            assert all(same[a,b] == 3 for a,b in combinations(indices(common),2))
        assert all(any(same[a,b] == 3 for a,b in combinations(triple,2))
                   for triple in combinations(indices(near[i]),3))
    gens = []
    rows = list(map(tuple, u))
    for i in range(6):
        w = u-u[:,i,None]*c[i]
        g = [rows.index(tuple(v)) for v in w]
        assert sorted(g) == list(range(27))
        assert np.array_equal(same[np.ix_(g,g)], same)
        assert np.array_equal(across[np.ix_(g,g)], across)
        gens.append(bytes(g + list(range(27,256))))
    return near, cross, gens


def representatives(gens):
    work = [bytes(range(27))]
    seen = set(work)
    # Breadth-first closure under the six reflections.
    for img in work:
        for perm in gens:
            tr = img.translate(perm)
            if tr not in seen:
                work.append(tr)
                seen.add(tr)
    assert len(work) == 51840
    acts = np.frombuffer(b''.join(work), dtype='u1').reshape(-1,27)
    bits = (np.uint32(1) << acts.astype('u4')).T.copy()

    def canonical(x):
        return int(np.bitwise_or.reduce(bits[list(indices(x))], axis=0).min())

    rep = {0}
    for size in range(12):
        yield sorted(rep)
        if size < 11:
            rep = {canonical(x | (1 << i)) for x in rep for i in indices(FULL ^ x)}


def remaining(a, near, cross):
    # a is the occupied part of U. Branch on the occupied part of -U.
    f, g = [0]*27, [0]*27
    for i in range(27):
        for j in indices(near[i]):
            common = (cross[i] & cross[j] & a).bit_count()
            if common >= 3:
                f[i] |= 1 << j
            if common == 5:
                g[i] |= 1 << j
    price = [5+(cross[i] & ~a).bit_count() for i in range(27)]

    def search(used, rem, cost):
        if cost >= 120:
            return
        if not rem:
            assert 5*(54-a.bit_count()-used.bit_count()) + sum(
                (cross[i] & ~a).bit_count() for i in indices(FULL ^ used)) == cost
            yield used, cost
            return
        i = max(indices(rem), key=lambda j:
                8*(g[j] & rem).bit_count() + (f[j] & (used | rem)).bit_count())
        tail = rem ^ (1 << i)
        more = used | (1 << i)
        allowed = tail & ~g[i]
        for j in indices(used & f[i]):
            allowed &= ~(f[i] & f[j])  # no triangles
        for j in indices(more):
            d = (more & f[j]).bit_count()
            if d >= 5:
                break
            if d == 4:
                allowed &= ~f[j]
        else:
            extra = sum(price[k] for k in indices(tail ^ allowed))
            yield from search(more, allowed, cost+extra)
        yield from search(used, tail, cost+price[i])

    yield from search(0, FULL, 5*(27-a.bit_count()))


def local():
    near, cross, gens = geometry()
    exceptions, sizes = [], []
    for rep in representatives(gens):
        sizes.append(len(rep))
        for holes in rep:
            a = FULL ^ holes
            exceptions.extend((a,b,cost) for b,cost in remaining(a,near,cross))
    print('Orbits by number of holes', sizes)
    print('Cases below 120', exceptions)
    assert sizes == [1,1,2,4,8,18,39,73,135,234,363,509]
    assert len(exceptions) == 1
    a,b,cost = exceptions[0]
    assert a.bit_count() == b.bit_count() == 17 and cost == 110
    for side, other in [(a,b),(b,a)]:
        degrees = []
        for i in indices(side):
            leaves = cross[i] & other
            degrees.append(leaves.bit_count())
            for j,k in combinations(indices(leaves),2):
                assert near[j] & (1 << k)
                # A second occupied common neighbor with distinct color from i.
                assert cross[j] & cross[k] & side & near[i]
        assert sorted(degrees) == [0]+[5]*16
    assert general[78] == Q(2**78,1)/Q(27,4)
    occupancy = Q(54,54+120//5)
    assert occupancy == Q(9,13) and occupancy*Q(4,3) == Q(12,13)
    print('Upper occupation', occupancy, 'upper density ratio', occupancy*Q(4,3))


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    verify_colors(projected_graph())
    local()
