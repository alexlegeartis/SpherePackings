"""All horizontal labels, including changes between lines."""
import json
from math import comb, lcm
from pathlib import Path

import numpy as np

from neighbors import CONSTANT, LABELS, check, main as verify_neighbors, vertical

HERE = Path(__file__).resolve().parent
ROWS = [(2, 3)] + [(k, w) for k in range(3, 7) for w in range(5)
                   if w in (0, 3, 4) or (k >= 4 and w == 1) or k >= 6]


def transform(colors):
    # Integer Walsh sums. No entry exceeds 2^17 in absolute value.
    n = len(colors)
    a = (np.arange(int(colors.max())+1)[:, None] == colors).astype(np.int32)
    width = 1
    while width < n:
        x = a.reshape(-1, 2, width)
        z = x[:, 0] - x[:, 1]
        x[:, 0] += x[:, 1]
        x[:, 1] = z
        width *= 2
    return a.T


def row_keys(a):
    # Signed entries are in [-2^17, 2^17]. Bias and use big-endian bytes
    # to retain lexicographic order without comparing 113 tiny fields.
    buf = np.ascontiguousarray(a + (1 << 17), dtype=">i4")
    return buf.view(f"V{buf.shape[1]*4}").ravel()


def classes(a):
    keys = a if a.ndim == 1 else row_keys(a)
    return np.unique(keys, return_inverse=True)[1].ravel()


def profiles(d):
    colors = classes(d.ravel())
    for _ in range(10):
        dual = classes(transform(colors))
        p = transform(dual)
        new = classes(p)
        if new.max() == colors.max():
            break
        colors = new
    else:
        raise ValueError("partition did not stabilize")
    sizes = [int(x) for x in np.bincount(dual)]
    check(len(sizes) == 113 and sizes == p[0].tolist(), "character classes")
    den = lcm(*sizes)
    labels = [i.bit_count() for i in range(16)]
    sig = np.column_stack((d.ravel().astype(np.int32), np.repeat(labels, 8192).astype(np.int32), p))
    rows = sig[np.unique(row_keys(sig), return_index=True)[1]].tolist()
    return den, [(h, w, [x*(den//a) for x, a in zip(row, sizes)])
                 for h, w, *row in rows]


def check_cycles(d, t, coeff):
    permitted = {key: value for key, value in zip(ROWS, coeff)}
    for k in range(1, 7):
        for m in range(16):
            if 6*int(d[m].max()) + k*(12-k) >= 96:
                check((k, m.bit_count()) in permitted, "cycle pair")
    # Translate and rotate so the first occupied vertex has index and mask 0.
    def visit(chosen, total):
        check(total >= 0, "negative cycle score")
        count = 1
        for j in range(chosen[-1][0]+2, 11):
            for m in range(16):
                score = total + t
                for i, p in chosen:
                    key = (min(j-i, 12-(j-i)), (m ^ p).bit_count())
                    if key not in permitted:
                        break
                    score += 2*permitted[key]
                else:
                    count += visit(chosen+[(j, m)], score)
        return count
    return visit([(0, 0)], t)


def validate_bound(d):
    data = json.loads((HERE/"all.json").read_text())
    t, *coeff = data["cycles"]
    u = data["pivot"]
    check(all(isinstance(a, int) for a in [t, u, *coeff]), "integer weights")
    check(len(coeff) == len(ROWS) and u >= 0, "local weights")
    weights = dict(zip(ROWS, coeff))
    cycles = check_cycles(d, t, coeff)
    hd, ht = profiles(d)
    vd, vt = vertical()
    n = len(vt)
    y = [0]*(113*n)
    for k, a in data["characters"].items():
        check(0 <= int(k) < len(y) and a >= 0 and isinstance(a, int), "coefficient")
        y[int(k)] = a
    tested = 0
    for h, weight, row in ht:
        c = [sum(b*a for b, a in zip(row, y[j::n])) for j in range(n)]
        for (k, w), (v, vals) in zip(LABELS, vt):
            if 6*h+v < 96:
                continue
            high = CONSTANT*hd*vd + sum(a*(hi if a >= 0 else lo)
                                        for a, (lo, hi) in zip(c, vals))
            if k == w and k:
                check((k, weight) in weights, "missing cycle edge")
                check(vd % comb(12, k) == 0, "denominator")
                high += weights[k, weight]*hd*(vd//comb(12, k))
            check(vd % 12 == 0, "neighbor denominator")
            if (k, w) == (0, 2):
                check(weight in (0, 3, 4), "root pair")
                high -= u*(1 if weight == 4 else 4)*hd*(vd//12)
            if (k, w) == (2, 2):
                high -= u*hd*(vd//6)
            if (k, w) == (2, 0):
                high += 3*u*hd*vd
            check(high <= 0, f"certificate failed at {(h, weight, k, w)}")
            tested += 1
    bound = (CONSTANT + sum(y) + t + 14*u)//CONSTANT
    check(bound == 7080, "full model")
    print(f"All labels, {cycles} normalized cycles, {tested} profiles, size <= {bound}")


if __name__ == "__main__":
    validate_bound(verify_neighbors())
