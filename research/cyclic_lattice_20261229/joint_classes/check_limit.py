"""One exact obstruction for the new joint class criterion in 23D."""

import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import ceil, comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "windows23"))
from check_barrier import E, gegen, positive
from fourier import H, check_radial

N = 2**23 - 1
R = [Q(i, 4) for i in range(4, 8)]
C = [Q(i, 4) for i in range(4, 12)]


def zeros(n):
    return [[Q(0)] * n for _ in range(n)]


def check_classes(rows, G):
    # A row gives the short type or 4 for no short, then the four
    # multiplicities at squared lengths 8, 9, 10, 11 and a repetition count.
    total = zeros(9)
    for row in rows:
        assert len(row) == 6 and all(type(x) is int and x >= 0 for x in row)
        h, a, b, c, d, weight = row
        assert h <= 4 and a <= 23 and weight > 0
        v = [1] + [int(h == i) for i in range(4)] + [a, b, c, d]
        for i, x in enumerate(v):
            for l, y in enumerate(v):
                total[i][l] += weight * x * y
    assert total == G
    print("PASS integer class distribution,", len(rows), "types,", N, "classes")


def main(path):
    data = json.loads(Path(path).read_text())
    assert all(type(x) is int for x in data["M"] + data["T"] + [data["vol"]])
    assert all(type(x) is int for row in data["tail"] for x in row)
    assert all(type(w) is int for _, _, _, w in data["W"])
    M = [Q(x) for x in data["M"]]
    assert len(M) == 4 and min(M) > 0 and sum(M) < N
    pairs = defaultdict(Q)
    shells = defaultdict(int)
    # Three class Gram tests. In the last, omit the constant and
    # omit diagonals from residual long lines.
    G, O = zeros(9), zeros(8)
    G[0][0] = N
    Ag = [zeros(8) for h in range(E + 1)]

    def line(x, w, residual=False):
        assert w > 0
        assert (2 * H * w).denominator == 1
        shells[4 * x] += int(2 * H * w)
        if x >= Q(23, 8):
            return
        i = C.index(x)
        G[i + 1][i + 1] += w
        G[0][i + 1] += w
        G[i + 1][0] += w
        for mat in Ag:
            mat[i][i] += w
        if not residual:
            O[i][i] += w

    def pair(i, j, a, w):
        r, s = R[i], R[j]
        b = 2 * (r + s) - a
        assert w > 0 and 1 <= a <= b
        z = (r + s - a) ** 2 / (4 * r * s)
        assert 0 <= z <= Q(9, 16)
        pairs[min(i, j), max(i, j), z] += w
        if b >= Q(23, 8):
            return
        for x, y in [(a, b), (b, a)]:
            k, l = C.index(x), C.index(y)
            G[k + 1][l + 1] += w
            O[k][l] += w
            z = (r - s) ** 2 / (a * b)
            assert 0 <= z <= Q(9, 16)
            for mat, val in zip(Ag, gegen(z)):
                mat[k][l] += w * val

    for x, w in zip(R, M):
        line(x, w)
    assert len(data["T"]) == 20
    for (i, j, k), weight in zip(combinations_with_replacement(range(4), 3), data["T"]):
        w = Q(weight)
        for _ in range(3):
            a = R[k]
            pair(i, j, a, w)
            line(2 * (R[i] + R[j]) - a, w)
            i, j, k = j, k, i
    for i, j, x, weight in data["W"]:
        a = Q(x)
        assert 0 <= i <= j < 4 and a >= 2
        pair(i, j, a, Q(weight))
    for j, w in data["tail"]:
        assert j >= 64
        line(Q(j, 32), Q(w), True)
    for name, Gmat in [("class constant", G), ("occupancy", O)]:
        assert positive(Gmat), name
    assert Ag[0] == [row[1:] for row in G[1:]]
    print("PASS class and occupancy matrices", flush=True)
    matrices = [zeros(4) for _ in range(E + 1)]
    for B in matrices:
        for i, v in enumerate(M):
            B[i][i] = v
    for (i, j, z), w in pairs.items():
        for h, a in enumerate(gegen(z)):
            B = matrices[h]
            B[i][j] += w * a
            B[j][i] += w * a
    total = matrices[0]
    slack = [[x - a * b for x, b in zip(row, M)] for row, a in zip(total, M)]
    assert not any(map(any, slack))
    for h in range(1, E + 1):
        assert positive(matrices[h]), h
        assert positive(Ag[h]), h
    moment = Q(1)
    bound = Q(0)
    for j in range(E + 1):
        bound += comb(E, j) * Q(9, 16) ** (E - j) * Q(7, 16) ** j * moment
        moment *= Q(2 * j + 1, 22 + 2 * j)
    for x, row in zip(M, total):
        assert (sum(row) - x) * bound < x
    for i, row in enumerate(Ag[0]):
        x = G[0][i + 1]
        assert (sum(row) - x) * bound < x
    print(
        "PASS exact pair totals, global and class angular matrices through order",
        2 * E,
        "and tail",
        flush=True,
    )
    low = check_radial(shells, data["vol"])
    assert low > Q(1, 2)
    assert type(data["vol"]) is int and data["vol"] > 0
    assert M == [47727, 18427, 3130467, 1490654]
    W = pairs[0, 0, Q(0)]
    J = Q(shells[8], 2 * H)
    # Every pair of lines at 9 in one class has inverse lengths 4 and 5
    # in this formal support. The q=7 line has q=9 companions counted by T[3].
    count9 = G[6][4]
    pairs9 = (G[6][6] - G[0][6]) / 2
    assert count9 == data["T"][3] and pairs9.denominator == 1
    m = count9 // M[3]
    needed = m * count9 - comb(m + 1, 2) * M[3]
    print("q=9 companion pairs", pairs9, "integer lower bound", needed)
    if "distribution" in data:
        assert low > Q(512482, 10**6) and pairs9 >= needed
        check_classes(data["distribution"], G)
    elif data.get("chord"):
        assert low > Q(512782, 10**6) and pairs9 >= needed
    else:
        assert low > Q(512746, 10**6) and pairs9 < needed
        assert needed - pairs9 == 112358
    assert W <= 11 * J and W <= 253 * (N - sum(M))
    assert M[1] + M[3] == 1509081 and M[1] + M[3] <= N - M[0] - ceil(W / 253)
    print(
        "PASS center density coefficient >",
        low * 10**6 // 1,
        "/ 1000000, window mass =",
        (M[1] + M[3]) // 1,
        flush=True,
    )


if __name__ == "__main__":
    for path in sys.argv[1:] or [
        HERE / f"{name}.json" for name in ("limit", "chord", "distribution")
    ]:
        main(path)
