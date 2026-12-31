"""Extension of a44/d5/angular.py to all three complete shells."""

from ownang import *
from math import comb
from pathlib import Path
import numpy as np


def read_blocks(path, n, borrow):
    from core import M, X, B, L, G, read_matrix, check_pd

    raw = json.loads(path.read_text())
    scale = raw["scale"]
    assert scale > 0 and raw["n"] == n and raw["borrow"] == borrow and 0 <= borrow <= 3
    mats = [read_matrix(m) / scale for m in raw["F"]]
    g = [Q(t, scale) for t in raw["g"]]
    r = Q(raw["r"], scale)
    assert len(g) == 16 and min(g) >= 0 and len(mats) == 15
    T = [c.P([1]), X]
    for j in range(2, 15):
        T.append(2 * X * T[-1] - T[-2])
    for i, m in enumerate(mats):
        q = 15 - i
        V = M([[T[j][h] for j in range(q)] for h in range(q)])
        assert m.nrows() == m.ncols() == q
        main = V * m * V.transpose()
        for block in B[:borrow]:
            if i >= len(block):
                continue
            R = M([[p[h] for p in L[: len(block) - i]] for h in range(q)])
            main += R * block[i] * R.transpose() * 10**6
        check_pd(main, q)
    W = b.symmetric_power([mats], T)
    a = b.repeated(W)
    h = a(1) / 6 + sum(g) / 2
    a += r + sum(v * p for v, p in zip(g, G[1:]))
    return W, a, h, r
