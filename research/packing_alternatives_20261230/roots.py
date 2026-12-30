"""Root stars over all half-integral E7^4 shifts. Run with Python 3 and g++."""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'mixed_neighbors39_20261229'))
from neighbors import SLOPES, digits, multiply, pack, phase, tables, tag

F8 = [0, 1, 14, 15, 22, 23, 24, 25]
PH = np.array([phase(i) for i in range(128)])
TAGS = np.array([[tag(a, i) for i in range(128)] for a in SLOPES])


def root_system():
    gram = 2*np.eye(7, dtype=int)
    for i, j in [(0, 1), (0, 2), (0, 4), (2, 3), (4, 5), (5, 6)]:
        gram[i, j] = gram[j, i] = -1
    # Close the simple roots under their reflections.
    roots = list(map(tuple, np.eye(7, dtype=int)))
    for v in roots:
        for i, s in enumerate(gram @ v):
            y = list(v)
            y[i] -= s
            if tuple(y) not in roots:
                roots.append(tuple(y))
    assert len(roots) == 126
    by_parity = {sum((int(r) & 1) << j for j, r in enumerate(v)): v for v in roots}
    assert len(by_parity) == 63
    return gram, by_parity


def symmetries(cost):
    gram, roots = root_system()
    assert len(set(PH)) == 128 and PH[0] == 0
    assert all(x ^ y in F8 and multiply(x, y) in F8 for x in F8 for y in F8)
    xy = {x ^ multiply(2, y): (x, y) for x in F8 for y in F8}
    assert len(xy) == 64 and set(SLOPES) <= set(F8)
    q = (cost[0]//8) % 2
    generators = []
    inv = np.argsort(PH)
    for b in F8:
        t = np.array([y ^ multiply(2, x ^ multiply(b, y)) for x, y in map(xy.get, range(64))])
        p = t + 64*(q[:64] ^ q[t])
        p = np.r_[p, p ^ 64]
        u = np.arange(128)
        assert sorted(p) == list(u) and np.array_equal(p[u[:, None] ^ u], p[:, None] ^ p)
        assert all(t[multiply(c, i)] == multiply(c, int(t[i])) for c in F8 for i in range(64))
        # Isometric lifts certify an action on differences, including all carries.
        images = np.array([roots[PH[p[inv[1 << j]]]] for j in range(7)])
        for signs in product([1, -1], repeat=7):
            mat = images*np.array(signs)[:, None]
            if np.array_equal(mat @ gram @ mat.T, gram):
                break
        else:
            raise ValueError('no integral lift')
        basis = np.array([digits(a) for a in PH])
        assert np.array_equal(((basis @ mat) % 2) @ (1 << np.arange(7)), PH[p])
        generators.append(p)

    group = [np.arange(128)]
    seen = {tuple(group[0])}
    for v in group:
        for g in generators:
            u = g[v]
            if tuple(u) not in seen:
                seen.add(tuple(u))
                group.append(u)
    assert len(group) == 504
    assert {v[1] & 63 for v in group} == set(range(1, 64))
    stab = [v for v in group if v[1] & 63 == 1]
    normal = {2*c for c in F8 if c}
    for x in set(range(64)) - set(F8):
        assert len({v[x] & 63 for v in stab} & normal) == 1
    print('Integral isometries', len(generators), 'actions on masks', len(group), flush=True)
    return generators


def depth_and_stars(exe):
    ix = np.array([pack(digits(a)) for a in PH])
    cost = np.array(tables())[ix[:, None] ^ (2*ix[None, :])]
    generators = symmetries(cost)
    common = ' '.join(map(str, np.r_[TAGS.ravel(), cost.ravel()]))+'\n'
    rows = subprocess.check_output([exe], input=common, text=True)
    reps = sorted(tuple(map(int, row.split()[2:])) for row in rows.splitlines())
    assert len(set(reps)) == len(reps) == 47
    seen = set(reps)
    masks = list(reps)
    for m in masks:
        for g in generators:
            y = tuple(int(g[i]) for i in m)
            if y not in seen:
                masks.append(y)
                seen.add(y)
    assert len(masks) == 2589
    doubles = np.bitwise_xor.reduce(TAGS[np.arange(4), np.array(masks)], axis=1)
    assert {m for m, k in zip(masks, doubles) if k == 0} == {(0,)*4, (64,)*4}
    print('Normalized masks 540816, depth >= 6 for', len(reps), 'representatives,',
          len(seen), 'masks, two with zero double', flush=True)
    data = np.r_[PH, np.column_stack([masks, doubles]).ravel(), np.arange(len(reps))]
    stats = subprocess.check_output([exe, 'stars'], input=common+' '.join(map(str, data)), text=True)
    total, *sizes = map(int, stats.split())
    print('Labels of depth >= 6', total, 'edge tests', len(sizes), 'maxima', sorted(Counter(sizes).items()))
    assert total == 277932 and len(sizes) == 4560 and max(sizes) == 8


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'stars'
        shared = (HERE.parent/'e7_fcc39_20261229/masks.cpp').read_text().split('int main()')[0]
        subprocess.run(['g++', '-O3', '-std=c++17', '-march=native', '-fopenmp',
                        '-x', 'c++', '-', '-o', exe], check=True, text=True,
                       input=shared+(HERE/'roots.cpp').read_text())
        depth_and_stars(exe)
