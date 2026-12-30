"""Orbit and simplex checks on MW92. Read PROJECTIONS.md in the previous search."""
from pathlib import Path
import ctypes
import json
import subprocess
import sys
import tempfile

import numpy as np
from scipy.linalg import qr
from sympy import Matrix

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'packing_search_20261230'
sys.path.insert(0, str(OLD))
from bounds import cap, general, ratio, GOAL
from scan import normals, orbit, ptr, score

KEY = np.random.default_rng(42).integers(1 << 44, size=92)


def walk(seed, ops):
    # Generate a table of words. Closure is separately checked on all seeds.
    layers = [seed[None, :]]
    steps = []
    offset = 0
    seen = {abs(int(seed @ KEY))}
    while True:
        y = layers[-1]
        z = np.vstack([y @ op for op in ops])
        assert abs(z).max() < 200
        fresh = []
        for j, key in enumerate(z @ KEY):
            k = abs(int(key))
            if k not in seen:
                seen.add(k)
                fresh.append(j)
        if not fresh:
            break
        a = np.array(fresh)
        steps.append([np.array(a[a//len(y)==j] % len(y) + offset) for j in range(len(ops))])
        offset += len(y)
        layers.append(z[fresh])
    assert len(seen) == 155664
    return steps


def images(v, steps, ops):
    y = np.empty((155664, 92), dtype=np.float32)
    y[0] = v
    n = 1
    # Row products are integers with all partial sums below 2^24.
    assert abs(v).max() < 100
    for level in steps:
        start = n
        for indices, op in zip(level, ops):
            assert not len(indices) or indices.max() < start
            y[n:n+len(indices)] = y[indices] @ op
            n += len(indices)
        assert np.abs(y[start:n]).max() < 100
    assert n == len(y)
    return y


def signed_permutations(y, ops):
    keys = y.astype(np.int16) @ KEY
    idx = np.argsort(abs(keys))
    assert np.min(np.diff(abs(keys[idx]))) > 0
    out = []
    for op in ops:
        z = y @ op
        assert np.abs(z).max() < 200
        h = z.astype(np.int16) @ KEY
        perm = idx[np.searchsorted(abs(keys[idx]), abs(h))]
        sign = np.where(keys[perm] == h, 1, -1).astype('f')[:, None]
        assert np.array_equal(z, y[perm]*sign)
        out.append((perm, sign))
    return out


def parent_contacts(dual, ops):
    g = np.load(HERE.parent/'mw92_sections_20261115/parent_certificate.npz')['G']
    y = orbit(g[0], ops)
    x = y @ dual
    assert (x % 47 == 0).all()
    x //= 47
    assert np.array_equal(x @ g, y) and np.all((x*y).sum(1) == 16)
    print('Parent vectors of squared norm 16', len(x), flush=True)
    return x


def multiplicity(contacts, b):
    # The sum of the rows of the label map is zero. Both signs of each
    # edge are present if a row of the product is the relevant difference.
    assert not b.sum(axis=0).any()
    z = contacts @ b.T
    units = np.eye(len(b), dtype=np.int64)
    return min(int(np.all(z == units[i]-units[j], axis=1).sum())
               for i in range(len(b)) for j in range(i))


def evaluate(lib, v, w, chunks, dual, contacts):
    y = np.vstack(chunks).astype(np.int64)
    y = np.vstack([y, -y])
    a = (y @ (dual @ v)).astype(np.int32)
    assert np.max(abs(a)) <= 200
    proj = y @ KEY
    assert len(np.unique(proj)) == len(y) and (proj != 0).all()
    out = np.empty((100000, 4), np.int32)
    count = lib.get5(len(y), ptr(proj), ptr(a), int(w), ctypes.c_int64(int(v @ KEY)),
                     ptr(out), len(out))
    assert 0 <= count <= len(out)
    rows = np.unique(np.sort(out[len(out)-count:], axis=1), axis=0)
    full, best = 0, 0
    contact_min = len(contacts)
    for item in rows:
        t = y[item]
        if (t.sum(axis=0)+v).any():
            continue
        h = t @ dual @ t.T
        value = score(h)
        if value is not None:
            full += 1
            contact_min = min(contact_min, multiplicity(contacts, np.vstack([t, v])))
            best = max(best, value/general[88])
    assert best <= 1 and contact_min > 0
    return len(y), full, best, contact_min


def main(lib):
    dual, ops, _ = normals.inputs()
    contacts = parent_contacts(dual, ops)
    seeds = np.array(json.loads((HERE/'orbits.json').read_text()), dtype=np.int64)
    assert seeds.shape == (300, 92)
    assert np.abs(seeds).max() < 100 and max(int(abs(x).max()) for x in ops) < 500
    assert seeds[:8].tolist() == json.loads((OLD/'normals.json').read_text())
    w = np.sum((seeds @ dual)*seeds, axis=1)
    assert min(w[8:]) == 204 and max(w) == 222
    assert cap(92, 3, 16, 47)*GOAL < 204 and ratio(92, 3) < 4
    assert (cap(92, 4, 16, 47, 2)*GOAL) // 1 == 36603
    assert ratio(92, 4) < 4
    start = seeds[0]+2*seeds[1]+3*seeds[2]+4*seeds[6]
    steps = walk(start, ops)
    ops = [a.astype('f') for a in ops]
    assert all(200*92*np.max(abs(op)) < 2**24 for op in ops)
    perm = signed_permutations(images(start, steps, ops), ops)
    # Test the 92 independent coordinate functions once. If they transform
    # according to perm, all other initial rows do by linearity.
    pool = np.vstack([images(seed, steps, ops)[:200] for seed in seeds[:4]])
    chosen = qr(pool.T.astype(float), pivoting=True, mode='economic')[2][:92]
    basis = pool[chosen].astype(np.int64)
    assert Matrix(basis.tolist()).det(method='domain-ge') != 0
    for unit in basis:
        y = images(unit, steps, ops)
        for op, (p, s) in zip(ops, perm):
            assert np.array_equal(y @ op, y[p]*s)
    print('Signed action certified', len(perm), len(y), flush=True)
    total = {}
    neighbors = [[] for _ in seeds]
    t = seeds @ dual
    seed_keys = set(map(int, abs(seeds @ KEY)))
    assert len(seed_keys) == len(seeds)
    for i, v in enumerate(seeds):
        y = images(v, steps, ops)
        assert int(np.max(abs(y)))*92*int(np.max(abs(t))) < 2**24
        keys = y.astype(np.int16) @ KEY
        ks, idx, back = np.unique(abs(keys), return_index=True, return_inverse=True)
        assert ks[0] and len(seed_keys.intersection(ks)) == 1
        u = y[idx]
        assert np.array_equal(y, u[back.ravel()] * np.sign(keys*1.)[:, None].astype('f')
                              * np.sign(keys[idx][back.ravel()])[:, None].astype('f'))
        total.setdefault(int(w[i]), []).append(2*len(idx))
        # A longer member is fixed. Retain every possible companion under
        # the necessary 2x2 determinant bound, in both signs.
        active = np.flatnonzero((w >= w[i]) & (w > 200))
        b = (t[active].astype('f') @ u.T).astype(np.int32)
        assert np.max(abs(b)) <= 222
        det = (w[i]*w[active])[:, None] - b*b
        for j, r in enumerate(active):
            ix = np.flatnonzero((det[j] > 0) & (det[j] <= 36603))
            if len(ix):
                neighbors[r].append(u[ix].astype(np.int16))
    assert sum(map(sum, total.values())) == 67377132
    print('Total signed normals', sum(map(sum, total.values())), flush=True)
    tested = 0
    for m in sorted(total):
        rows = [evaluate(lib, seeds[j], w[j], neighbors[j], dual, contacts)
                for j in np.flatnonzero(w==m) if m>200]
        summary = ''
        if rows:
            counts, hits, best, mults = zip(*rows)
            summary = (f'neighbors {min(counts)}..{max(counts)} rank-four {sum(hits)} '
                       f'max ratio {float(max(best))**0.5:.10f}')
            tested += sum(hits)
            if sum(hits):
                summary += f' min contacts {min(mults)}'
        print(m, len(total[m]), sum(total[m]), *([summary] if summary else []), flush=True)
    assert tested == 176


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)/'join.so'
        subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-fPIC', '-shared',
                        '-fopenmp', OLD/'join.cpp', '-o', target], check=True)
        main(ctypes.CDLL(str(target)))
