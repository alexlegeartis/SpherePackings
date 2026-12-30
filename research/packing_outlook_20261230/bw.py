"""Finite pilot for unions of cosets of a fixed subspace of the BW labels.

The rank-six condition used here is sufficient for the geometric packing.
Failure of this condition is not a proof of an actual short displacement.
"""
import json
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BW = HERE.parent / "bw64_layers_20261212"
sys.path.insert(0, str(BW))
from verify import EVEN

G = json.loads((BW / "section-55.json").read_text())["generators"]
PAIRS = list(combinations(range(6), 2))


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def span(vectors):
    v = [0]
    for x in vectors:
        v.extend([y ^ x for y in v])
    return np.array(v, dtype=np.int64)


def pivots(vectors):
    p = {}
    for x in vectors:
        while x:
            i = x.bit_length()-1
            if i not in p:
                p[i] = x
                break
            x ^= p[i]
    return p


def polar_quotient(n, h):
    # Polar pairing reverses bit order. Solve for the leading bits.
    p = pivots([int(f"{x:032b}"[::-1], 2) & ((1 << n)-1) for x in h])
    space = []
    for i in range(n):
        if i not in p:
            y = 1 << i
            for j, v in sorted(p.items()):
                y |= ((v & y).bit_count() % 2) << j
            space.append(y)
    old = pivots(h)
    full = pivots(h + space)
    check(len(old) == len(h) and len(full) == n-len(p), "quotient dimension")
    return [v for j, v in full.items() if j not in old]


def q(v):
    x = 0
    for i in range(16):
        x ^= (v >> i) & (v >> (31-i)) & 1
    return x


def pfaffian(vertices, a):
    if len(vertices) == 2:
        return a[PAIRS.index(tuple(vertices))]
    w = 0
    for j in range(1, len(vertices)):
        w ^= (a[PAIRS.index((vertices[0], vertices[j]))] &
              pfaffian(vertices[1:j]+vertices[j+1:], a))
    return w


def walsh(v):
    # Over F2 an alternating 6-by-6 matrix has rank 6 iff its Pfaffian is 1.
    out = np.zeros(len(v), dtype=bool)
    for m in EVEN:
        inds = np.flatnonzero((((v >> EVEN.index(m)) & 1) == 0) & ~out)
        if len(inds):
            w = v[inds]
            a = [(w >> EVEN.index(m ^ (1 << i) ^ (1 << j))) & 1 for i, j in PAIRS]
            out[inds] = pfaffian(list(range(6)), a)
    return out


def sufficient(v):
    out = walsh(v)
    for pair in (p for p in EVEN if p.bit_count() == 2):
        ix = np.flatnonzero(~out)
        if not len(ix):
            break
        w = v[ix]
        z = w.copy()
        for j, m in enumerate(EVEN):
            if (m & pair) == pair:
                z ^= (w >> j & 1) << EVEN.index(m ^ pair)
        out[ix] = walsh(z)
    return out


def pilot(n, k):
    h = G[:k]
    w = span(polar_quotient(n, h))
    ix = np.flatnonzero(q(w) == 0)[1:]
    for y in span(h):
        ix = ix[sufficient(w[ix] ^ y)]
    allowed = np.zeros(len(w), dtype=bool)
    allowed[ix] = True
    # Translate one coset to zero. Look for a clique among all other cosets.
    target = 1 << (10-k)

    def visit(left, need):
        if need == 0:
            return True
        if len(left) < need:
            return False
        for i in range(len(left)-need+1):
            tail = left[i+1:]
            if visit(tail[allowed[tail ^ left[i]]], need-1):
                return True
        return False

    wins = visit(ix, target)
    print("ambient", n, "fixed rank", k, "candidates", len(ix),
          "need", target, "additional cosets, found", wins, flush=True)
    check(not wins, "larger code found")


if __name__ == "__main__":
    check(len(pivots(G)) == 10 and max(G) < 1 << 27, "reference")
    check(not q(span(G)).any() and sufficient(span(G)[1:]).all(), "reference distance")
    for args in [(27, 8), (27, 7), (27, 6), (32, 8), (32, 7)]:
        pilot(*args)
