"""Independent choices of the four half-radical shifts in dimension 39."""
import json
from math import comb, lcm, sqrt
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from a11 import CONSTANT, LABELS, MODELS, UNIT2, vertical
from fcc import check, digits, pack, phase, tables, tag

HERE = Path(__file__).resolve().parent
ROWS = [(2, 3)] + [(k, w) for k in range(3, 7) for w in range(5)
                   if w in (0, 3, 4) or (k >= 4 and w == 1) or k >= 6]


def distance_table(cost, slopes):
    # Return twice the minimum squared distance, in order (mask, syndrome).
    local = np.array([[cost[2*pack(digits(phase(t))) ^ p] for t in range(128)]
                      for p in (0, pack(digits(82)))], dtype=np.int64)
    tables = [np.r_[0, np.full(8191, 200)]]
    for a in slopes:
        ix = np.array([tag(a, t) for t in range(128)])[:, None] ^ np.arange(8192)
        tables = [(z[ix] + c[:, None]).min(axis=0) for c in local for z in tables]
    d = np.array(tables)
    check(int(d.max()) == 26 and not (d % 2).any(), "horizontal depths")
    check(np.array_equal(d[1:, :4096], d[1:, 4096:]), "radical carry")
    return d//2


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


def classes(a):
    return np.unique(a, axis=0, return_inverse=True)[1].ravel()


def profiles(d, degree):
    colors = classes(d.ravel())
    # Just a deterministic numbering for the certificate. The full second
    # transform is evaluated at every horizontal point and uses no orbit assumption.
    dual = classes(transform(colors))
    colors = classes(transform(dual))
    dual = classes(transform(colors))
    p = transform(dual)
    sizes = [int(x) for x in np.bincount(dual)]
    check(len(sizes) == 52 and sizes == p[0].tolist(), "character classes")
    den = lcm(*sizes)
    labels = [i.bit_count() for i in range(16)]
    sig = np.column_stack((d.ravel(), np.repeat(labels, 8192), np.tile(degree, 16), p))
    rows = np.unique(sig, axis=0).tolist()
    return den, [(h, w, deg, [x*(den//a) for x, a in zip(row, sizes)])
                 for h, w, deg, *row in rows]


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


def check_neighbors(d):
    for mask in range(16):
        hits = np.where(d[mask] >= 13)[0]
        if mask.bit_count() == 3:
            check(not np.any(d[mask] == 12), "weight-three root threshold")
        if len(hits):
            check(mask.bit_count() == 3 and len(hits) == 72, "gap two")
            adj = d[0, np.bitwise_xor.outer(hits, hits)] >= 12
            check(np.array_equal(adj, np.bitwise_xor.outer(hits, hits) == 4096),
                  "unique partner inside each mask")
        if mask.bit_count() == 2:
            check(int(d[mask].max()) < 12, "distinct masks")


def stars(d):
    # For 12 sites differing by roots, enumerate each single-mask part
    # after translation of one integral label to zero.
    vertices = np.where(d[0] == 12)[0]
    diff = np.bitwise_xor.outer(vertices, vertices)
    graph = d[0, diff] == 12
    degree = np.zeros(8192, dtype=np.int64)
    degree[vertices] = graph.sum(axis=1)
    check(set(degree[vertices].tolist()) == {0, 64, 80}, "degrees")
    check(vertices[degree[vertices] == 0].tolist() == [4096], "isolated radical")
    check(all(int(d[m].max()) < 12 for m in range(16) if m.bit_count() in (1, 2)),
          "root masks")

    def bits(line):
        return sum(1 << int(j) for j in np.flatnonzero(line))

    upper = [bits(row) >> (j+1) << (j+1) for j, row in enumerate(graph)]
    heavy = [bits(row) for row in (degree[diff] != 80)]
    score = [3 if x == 80 else 5 for x in degree[vertices].tolist()]
    best = [0]*9

    def visit(left, chosen, size, total, edges):
        check(size <= 8 and total <= 21, "weighted clique")
        best[size] = max(best[size], edges)
        while left:
            bit = left & -left
            left ^= bit
            i = bit.bit_length()-1
            added = 15*size+4*((score[i] == 5)+(chosen & heavy[i]).bit_count())
            visit(left & upper[i], chosen | bit, size+1, total+score[i], edges+2*added)

    visit((1 << len(vertices))-1, 0, 1, 0, 0)
    for x in range(1, 9):
        for y in range(min(8, 12-x)+1):
            check(best[x]+best[y]+6*x*y <= 105*(x+y), "two complementary masks")
            if max(x, y) <= 2:
                check(x*(x-1)+y*(y-1)+10*x*y <= 11*(x+y), "weight three")
    # Two opposite 12-site neighborhoods, both nonempty. Every pair of
    # neighbors of the same opposite vertex must differ by the radical.
    def forced(x, y, overlap):
        if x == 3:
            return 2*y
        return 2*int(x == 2 and y > overlap)

    for x in range(1, 4):
        for y in range(1, 4):
            for a in range(min(x, y)+1):
                if (x == 3 and a < y) or (y == 3 and a < x):
                    continue
                r = forced(x, y, a)+forced(y, x, a)
                score_bound = 19*(x*(x-1)+y*(y-1))
                check(score_bound+210*(x*y-a) <= 105*(x+y)+124*r+38*a,
                      "paired neighborhoods")
    print("  Maximum ordered scores by size", best[1:])
    return degree


def certify(d):
    data = json.loads((HERE/"cycles.json").read_text())
    t, coeff = data["diagonal"], data["cycle"]
    u, r, z = data["root"], data["integral"], data["opposite"]
    check(all(isinstance(a, int) for a in [t, u, r, z, *coeff]), "integer weights")
    check(len(coeff) == len(ROWS) and min(u, r, z) >= 0, "local weights")
    weights = dict(zip(ROWS, coeff))
    cycles = check_cycles(d, t, coeff)
    check_neighbors(d)
    hd, ht = profiles(d, stars(d))
    vd, vt = vertical()
    n = len(vt)
    y = [0]*(52*n)
    for k, a in data["characters"].items():
        check(0 <= int(k) < len(y) and a >= 0 and isinstance(a, int), "coefficient")
        y[int(k)] = a
    tested = 0
    for h, weight, deg, row in ht:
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
            check(vd % lcm(66, 126, 630, 12) == 0, "neighbor denominator")
            if (k, w) == (0, 2):
                check(weight in (0, 3, 4), "root pair")
                high -= u*(5 if weight == 3 else 1)*hd*(vd//66)
                score = 3 if weight == 4 else 0
                if weight == 0:
                    high -= r*(3 if deg == 80 else 5)*hd*(vd//126)
                    score = (15 if deg == 80 else 19) - 124*int(deg == 0)
                high -= z*score*hd*(vd//630)
            if (k, w) == (2, 2):
                high -= z*hd*(vd//12)
            if (k, w) == (2, 0):
                high += z*57*hd*(vd//630)
            check(high <= 0, f"certificate failed at {(h, weight, k, w)}")
            tested += 1
    bound = (CONSTANT + sum(y) + t + u + r + z)//CONSTANT
    check(bound == 5737 and bound**2*UNIT2 < 1, "replay")
    print(f"  {cycles} normalized cycles, {tested} profile tests, size <= {bound}")
    print(f"  Unit-scale density ratio upper bound {sqrt(UNIT2)*bound:.10f}")


def main():
    cost = tables()
    with TemporaryDirectory() as work:
        exe = Path(work)/"mix"
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                        "-march=native", "-fopenmp", str(HERE/"mix.cpp"), "-o", str(exe)],
                       check=True)
        for i, slopes in enumerate(MODELS):
            print(f"Model {i}, independent half-radical shifts", flush=True)
            depth = distance_table(cost, slopes)
            degrees = set()
            for mask in range(16):
                hits = np.where(depth[mask] >= 13)[0]
                if len(hits):
                    adj = depth[0, np.bitwise_xor.outer(hits, hits)] >= 12
                    degrees.update(adj.sum(axis=1).tolist())
            check(degrees == ({36} if i == 0 else {1}), "gap-two graph")
            print("  Number of partners per label within a gap-two mask", *degrees)
            if i == 1:
                certify(depth)
            print("  Testing independent affine choices on the parity classes", flush=True)
            subprocess.run([exe, HERE/f"columns{i}.txt"], input=depth.astype(np.uint8).tobytes(),
                           check=True, env=dict(os.environ, OMP_NUM_THREADS=os.getenv(
                               "OMP_NUM_THREADS", "8")))


if __name__ == "__main__":
    main()
