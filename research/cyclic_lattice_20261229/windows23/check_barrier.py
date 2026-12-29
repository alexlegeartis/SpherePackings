"""Fixed dimension 23. Verify the dual examples using only the standard library."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, ceil
from pathlib import Path
from fourier import H, check_radial

if not __debug__:
    raise RuntimeError("Run without -O")
R = [F(z, 100) for z in (100, 149, 151, 199)]
N = 2**23 - 1
D = len(R)
E = 80
TAU = F(7, 20)


def chi(b):
    return max(0, 1 - (b - 2) / TAU) ** 2


def positive(mat):
    while mat:
        x = mat[0][0]
        if x <= 0:
            return False
        mat = [
            [mat[i][j] - mat[0][i] * mat[0][j] / x for i in range(1, len(mat))]
            for j in range(1, len(mat))
        ]
    return True


def gegen(z):
    # a is C_(2j)(t), b represents C_(2j+1)(t)/t, z=t^2.
    a = b = F(1)
    yield a
    for l in range(1, E * 2, 2):
        a = ((2 * l + 21) * z * b - l * a) / (l + 21)
        yield a
        b = ((2 * l + 23) * a - (l + 1) * b) / (l + 22)


def angular(M, pairs):
    mats = [
        [[F(v if i == j else 0) for i in range(D)] for j, v in enumerate(M)] for _ in range(E + 1)
    ]
    for (i, j, z), w in pairs.items():
        assert 0 <= z <= F(9, 16)
        for k, g in enumerate(gegen(z)):
            mats[k][i][j] += w * g
            mats[k][j][i] += w * g
    assert mats[0] == [[x * y for x in M] for y in M]
    for k, mat in enumerate(mats[1:], 1):
        assert positive(mat), k
    moment = F(1)
    bound = F(0)
    for j in range(E + 1):
        bound += comb(E, j) * F(9, 16) ** (E - j) * F(7, 16) ** j * moment
        moment *= F(2 * j + 1, 22 + 2 * j)
    assert (sum(M) - 1) * bound < 1
    print("  Angular check: exact pair totals, orders 2 through", 2 * E, "and analytic tail")


def cost(n, load):
    assert n > 0 and load >= 0
    m, rem = divmod(ceil(load), n)
    assert m + (rem != 0) <= 23
    return n * comb(m, 2) + rem * m


def verify(name, target, rho):
    dat = json.loads(Path(__file__).with_name(name + ".json").read_text())
    M, T, W = [dat[x] for x in ("M", "T", "W")]
    assert len(M) == D and sum(M) < N and len(T) == 20 and len(W) == 172
    assert all(type(v) is int and v > 0 for v in M + T + W + [dat["vol"]])
    count = sum(M[1:])
    assert count == target
    print(name, "short lines", sum(M), "windows", count)
    pairs = defaultdict(int)
    shells = defaultdict(int)
    load = [F(0) for _ in range(D)]
    for a, m in zip(R, M):
        shells[4 * a] += 2 * H * m
    for ijk, w in zip(combinations_with_replacement(range(D), 3), T):
        for k in range(3):
            i, j, h = ijk[k:] + ijk[:k]
            r, s, a = R[i], R[j], R[h]
            z = (r + s - a) ** 2 / (4 * r * s)
            pairs[min(i, j), max(i, j), z] += w
            b = 2 * (r + s) - a
            assert b > 2
            shells[4 * b] += 2 * H * w
            load[h] += w * chi(b)
    pos = 0
    for i, j in combinations_with_replacement(range(D), 2):
        r, s = R[i], R[j]
        for l in range(19 if i + j else 1):
            a = 2 + (r + s - 2) * l / 18
            z = (r + s - a) ** 2 / (4 * r * s)
            pairs[i, j, z] += W[pos]
            pos += 1
    empty = F(0)
    for idx, wt in dat["tail"]:
        assert type(idx) is int and idx >= 64 and type(wt) is int and wt > 0
        shells[F(idx, 8)] += wt
        empty += F(wt, 2 * H) * chi(F(idx, 32))
    penalty = cost(N - sum(M), empty) + sum(cost(m, y) for m, y in zip(M, load))
    assert penalty <= W[0]
    print("  Class check: required", penalty, "available", W[0])
    angular(M, pairs)
    low = check_radial(shells, dat["vol"])
    assert low > rho
    empty_classes = N - sum(M)
    orth_limit = min(253 * empty_classes, (11 * shells[8]) // (2 * H))
    if name == "count":
        assert W[0] > orth_limit
    # q=7.96 is in (8-0.05,8). There are no lines with 4<q<4.05.
    # Every representation by two minima would need its own output line.
    assert T[3] > M[3] and 0 < 8 - 4 * R[3] < F(1, 20) < 4 * R[1] - 4
    print("  Lattice obstruction: representations", T[3], "exceed", M[3])
    print(
        "  Center coefficient >",
        str(rho),
        "orthogonal pairs",
        W[0],
        "lattice limit",
        orth_limit,
    )


if __name__ == "__main__":
    verify("count", 8000000, F(5008, 10000))
    verify("density", 5000000, F(5645, 10000))
