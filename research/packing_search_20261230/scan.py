"""Look for better simplex sections of the fixed MW92 parent."""
import argparse
import ctypes
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from sympy import Matrix
from bounds import general

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'packing_outlook_20261230'))
import normals


def orbit(seed, ops):
    seen = set()
    chunks = []
    layer = seed[None, :]
    while len(layer):
        assert np.abs(layer).max() <= 100
        fresh = []
        for i, row in enumerate(layer.astype(np.int8)):
            if row.tobytes() not in seen:
                seen.add(row.tobytes())
                seen.add((-row).tobytes())
                fresh.append(i)
        if not fresh:
            break
        chunk = layer[fresh]
        chunks.append(chunk)
        layer = np.vstack([chunk @ op for op in ops])
    pos = np.vstack(chunks)
    return np.vstack([pos, -pos])


def stock():
    dual, ops, _ = normals.inputs()
    seeds = np.array(json.loads((HERE / 'normals.json').read_text()), dtype=np.int64)
    orbits = [orbit(seed, ops) for seed in seeds]
    lengths = [len(v) for v in orbits]
    assert lengths == [51888]*2 + [6768]*2 + [6486]*2 + [103776]*2
    anchors = np.cumsum([0]+lengths[:-1])
    x = np.vstack(orbits)
    z = x @ dual
    m = np.sum(z*x, axis=1)
    assert np.array_equal(m, np.repeat([182,182,184,184,192,192,200,200], lengths))
    # Every integer dot product, including all partial sums, is exact in float32.
    assert 92*np.abs(z).max()*np.abs(x).max() < 2**24
    coeff = np.random.default_rng(42).integers(1 << 44, size=92)
    assert int(np.abs(x).max())*92*(1 << 44) < 2**59
    keys = x @ coeff
    assert len(np.unique(keys)) == len(x) and np.all(keys != 0)
    print('Signed normals', len(x), 'orbit sizes', *lengths, flush=True)
    return x, z, m, keys, anchors


def ptr(arr):
    assert arr.flags.c_contiguous
    return ctypes.c_void_p(arr.ctypes.data)


def adjacency(x, z, v):
    ip = np.empty((len(v), len(v)), np.int8)
    f = x[v].T.astype('f')
    for j in range(0, len(v), 384):
        block = z[v[j:j+384]].astype('f') @ f
        ip[j:j+384] = np.clip(block, -127, 127).astype(np.int8)
    return ip


def candidates(lib, data, size, anchor, parts):
    x, z, m, keys, _ = data
    norm = int(m[anchor])
    a = (x @ z[anchor]).astype(np.int32)
    lo, hi = -norm+1, norm-1
    if size == 6:
        lo, hi = -101, (-10 if norm <= 192 else -20)
    if size == 7:
        lo, hi = -55, {182:-14, 184:-18, 192:-20, 200:-28}[norm]
    v = np.flatnonzero((m <= norm) & (lo <= a) & (a <= hi))
    v = v[np.argsort(a[v], kind='stable')]
    k, dot = keys[v], a[v]
    fixed = ctypes.c_int64(int(keys[anchor]))
    assert k.dtype == np.int64 and dot.dtype == np.int32
    args = [len(k), ptr(k), ptr(dot), norm, fixed]
    if size == 4:
        nb = np.flatnonzero(3*dot <= -norm).astype(np.int32)
        args = [len(k), ptr(k), len(nb), ptr(nb), fixed]
    if size >= 6:
        ip = adjacency(x, z, v)
        args.extend([ptr(ip), hi])
    scan = getattr(lib, 'get'+str(size))
    out = np.empty((1_000_000, size-1), np.int32)
    rows = []
    for part in range(parts if size == 7 else 1):
        extra = [parts, part] if size == 7 else []
        count = scan(*args, ptr(out), len(out), *extra)
        assert 0 <= count <= len(out)
        tail = out[len(out)-count:]
        rows.append(np.c_[v[tail], np.full(count, anchor)])
    unique = np.unique(np.sort(np.vstack(rows), axis=1), axis=0)
    valid = unique[np.all(x[unique].sum(axis=1) == 0, axis=1)]
    return valid, (lo, hi), len(v)


def score(h):
    k = len(h)
    g = Matrix(h.tolist())
    det = int(g.det())
    if not det:
        return None
    metric = 47*g.inv()
    beta = max([metric[i,i] for i in range(k)] +
               [metric[i,i]+metric[j,j]-2*metric[i,j] for i in range(k) for j in range(i)])
    if beta >= 16:
        return Q(0)
    b = Q(int(beta.p), int(beta.q))
    return Q((k+1)**2 * 47**k, det * 47**14)*((16-b)/4)**(92-k)


def search(lib, wide, parts):
    data = stock()
    x, z, m, _, anchors = data
    dens = general
    for size in range(4, 8 if wide else 6):
        dim = 93-size
        best = Q(0)
        cache = {}
        for j, i in enumerate(anchors):
            rows, bounds, neighbors = candidates(lib, data, size, i, parts)
            count = 0
            local = Q(0)
            for row in rows:
                assert len(set(row)) == size
                gram = z[row] @ x[row].T
                if size >= 6:
                    dots = gram[np.tril_indices(size, -1)]
                    assert bounds[0] <= min(dots) and max(dots) <= bounds[1]
                h = gram[:-1,:-1]
                key = h.tobytes()
                if key not in cache:
                    cache[key] = score(h)
                d = cache[key]
                if d is not None:
                    local = max(local, d)
                    count += 1
            if local > dens[dim]:
                raise ValueError(f'Check a possible improvement in {dim}D at anchor {j}')
            print(dim, 'anchor', j, 'norm', m[i], 'neighbors', neighbors, 'rank-full', count,
                  'best/record', f'{float(local/dens[dim])**0.5:.10f}' if count else '-',
                  flush=True)
            best = max(best, local)
        print(dim, 'best squared ratio', best/dens[dim], flush=True)
        assert best == dens[dim]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wide', action='store_true', help='also run restricted 87D and 86D')
    parser.add_argument('--parts', type=int, default=1, help='split 86D hash tables by sum')
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.parts <= 256:
        raise ValueError('Run without -O and with 1 to 256 parts')
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)/'join.so'
        subprocess.run(['g++', '-O3', '-std=c++17', '-fopenmp', '-march=native',
                        '-shared', '-fPIC', HERE/'join.cpp', '-o', target], check=True)
        search(ctypes.CDLL(str(target)), args.wide, args.parts)
