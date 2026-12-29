"""Test the old 23D formal counts on the new class moment matrices."""

import json
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np
from verify_joint import HERE, Joint


def val(f, x):
    r = 0
    for v in reversed(f):
        r = v + x * r
    return r


def example(r, path):
    dat = json.loads(path.read_text())
    N = 2**23 - 1
    M, T, W = [dat[x] for x in ("M", "T", "W")]
    rr = [Q(z, 100) for z in [100, 149, 151, 199]]
    G = [np.zeros((n, n), dtype=object) for n in (r.ks + r.kl + 1, r.ks + r.kl)]
    G[0][0, 0] = N

    @lru_cache(None)
    def feature(x):
        if x < 2:
            return np.array([0, *[val(f, x) for f in r.short], *([0] * r.kl)], dtype=object)
        assert x <= 2 + r.tau
        return np.array([0, *([0] * r.ks), *[val(f, x) for f in r.long]], dtype=object)

    def one(x, w):
        if x > 2 + r.tau:
            return
        a = feature(x)
        G[0][:] += w * np.outer(a, a)
        G[0][0, :] += w * a
        G[0][:, 0] += w * a
        G[1][:] += w * Q(x * x, 4) * np.outer(a[1:], a[1:])

    def pair(a, b, diff, w):
        if b > 2 + r.tau:
            return
        x = feature(a)
        y = feature(b)
        s = np.outer(x, y) + np.outer(y, x)
        G[0][:] += w * s
        G[1][:] += w * Q(23 * diff**2 - a * b, 88) * s[1:, 1:]

    for i, w in enumerate(M):
        one(rr[i], w)
    for (i, j, k), w in zip(combinations_with_replacement(range(4), 3), T):
        for _ in range(3):
            a = rr[k]
            b = 2 * (rr[i] + rr[j]) - a
            one(b, w)
            pair(a, b, rr[i] - rr[j], w)
            i, j, k = j, k, i
    ix = 0
    for i, j in combinations_with_replacement(range(4), 2):
        for m in range(19 if i + j else 1):
            a = 2 + (rr[i] + rr[j] - 2) * m / 18
            b = 2 * (rr[i] + rr[j]) - a
            pair(a, b, rr[i] - rr[j], W[ix])
            ix += 1
    for j, w in dat["tail"]:
        one(Q(j, 32), Q(w, 2 * 10**9))
    assert ix == len(W) and len(T) == 20 and len(M) == 4
    return G


# Integer negative directions, found numerically, checked over the rationals.
directions = {
    "count": [
        [-3036, -2713, -3022, -3183, -2562, -1778, 4772, -2486, -387, 1297, -4863],
        [-780, -616, -423, -512, -589, 1284, -528, -1477, 4477, -8606],
    ],
    "density": [
        [3086, 1852, 2760, 3451, 2412, 1003, -4726, 1916, 421, -101, 5874],
        [71, 434, -149, -470, 43, 4480, 6796, 4505, 3402, 1202],
    ],
}


def check():
    r = Joint(HERE / "certificates/n23.json")
    assert (r.n, r.ks, r.kl, r.tau, r.power) == (23, 5, 5, Q(17, 20), 4)
    for name in directions:
        G = example(r, HERE.parent / "windows23" / (name + ".json"))
        for i, A in enumerate(G):
            h = np.array(directions[name][i], dtype=object)
            val = Q(h @ A @ h, 10**8)
            assert val < 0
            print(f"PASS {name} class order {2 * i}, quadratic value < {val // 1 + 1} < 0")


if __name__ == "__main__":
    check()
