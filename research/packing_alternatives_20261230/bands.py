"""Partial checks in dimensions 86 and 87 with one new normal."""
import ctypes
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from mw import HERE, OLD, KEY, general, normals, ptr, score, parent_contacts, multiplicity
from scan import adjacency, stock


def run(lib):
    dual, ops, _ = normals.inputs()
    contacts = parent_contacts(dual, ops)
    seeds = np.array(json.loads((HERE/'orbits.json').read_text()), dtype=np.int64)
    x, z, m, keys, _ = stock()
    assert np.array_equal(keys, x @ KEY)
    for size, lo, hi in [(6, -101, -15), (7, -55, -22)]:
        dim = 93-size
        best = hits = tested = 0
        minimum = len(contacts)
        for anchor in seeds:
            w = int(anchor @ dual @ anchor)
            if not 204 <= w <= 208:
                continue
            tested += 1
            a = x @ (dual @ anchor)
            ix = np.flatnonzero((a >= lo) & (a <= hi) & (m <= 192))
            ix = ix[np.argsort(a[ix])]
            dot = a[ix].astype('i')
            k = keys[ix]
            ip = adjacency(x, z, ix)
            out = np.empty((100000, size-1), 'i')
            scan = getattr(lib, 'get'+str(size))
            extra = [] if size == 6 else [1, 0]
            count = scan(len(k), ptr(k), ptr(dot), w, ctypes.c_int64(int(anchor @ KEY)),
                         ptr(ip), hi, ptr(out), len(out), *extra)
            assert 0 <= count <= len(out)
            for row in np.unique(np.sort(ix[out[len(out)-count:]], axis=1), axis=0):
                if (x[row].sum(axis=0)+anchor).any():
                    continue
                h = z[row] @ x[row].T
                dots = h[np.tril_indices(size-1, -1)]
                assert lo <= min(dots) and max(dots) <= hi
                s = score(h)
                if s is not None:
                    hits += 1
                    minimum = min(minimum, multiplicity(contacts, np.vstack([x[row], anchor])))
                    best = max(best, s/general[dim])
        assert tested == 20 and best <= 1 and minimum > 0
        assert hits == (24 if size == 6 else 0)
        print(dim, 'anchors', tested, 'band', lo, hi, 'rank-full', hits,
              'best ratio', float(best)**0.5 if hits else '-',
              'min contacts', minimum if hits else '-', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)/'join.so'
        subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-fPIC', '-shared',
                        '-fopenmp', OLD/'join.cpp', '-o', target], check=True)
        run(ctypes.CDLL(str(target)))
