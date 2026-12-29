"""Produce all interlayer separation tests for the five E7 blocks in dimension 39."""
from fractions import Fraction
from itertools import product
from math import isqrt, sqrt
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SLOPES = [0, 1, 14, 15, 22]
COLUMNS = [1, 7, 8, 27, 38, 44, 82]
LIFTS = [([82]*5, 3036), ([86, 10, 52, 104, 41], 434),
         ([19]*5, 7116), ([39, 123, 69, 25, 88], 1606)]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def phase(label):
    out = 0
    for bit, m in enumerate(COLUMNS):
        if label >> bit & 1:
            out ^= m
    return out


def multiply(x, y):
    out = 0
    while y:
        if y & 1:
            out ^= x
        x <<= 1
        if x & 64:
            x ^= 67
        y >>= 1
    return out


def tag(a, t):
    x = t & 63
    return x + (multiply(a, x) << 6) + ((t >> 6) << 12)


def digits(x):
    return [(x >> j) & 1 for j in range(7)]


def pack(x):
    return sum((v & 3) << (2*i) for i, v in enumerate(x))


def tables():
    # 60 G = F^T diag(w) F.
    F = [[2,-1,-1,0,-1,0,0], [0,3,-1,0,-1,0,0], [0,0,4,-3,-2,0,0],
         [0,0,0,5,-2,0,0], [0,0,0,0,4,-5,0], [0,0,0,0,0,3,-4],
         [0,0,0,0,0,0,1]]
    w = [30,10,5,3,3,5,40]
    edges = [(0,1),(0,2),(0,4),(2,3),(4,5),(5,6)]
    for i in range(7):
        for j in range(i, 7):
            a = sum(w[k]*F[k][i]*F[k][j] for k in range(7))
            check(a == 60*(2 if i == j else -int((i,j) in edges)), "Gram")
    det = Fraction(1)
    for i, row in enumerate(F):
        det *= Fraction(w[i]*row[i]**2, 60)
    check(det == 2, "E7 determinant")
    best = [100]*16384
    v = [0]*7

    def visit(i, budget, key):
        if i < 0:
            check(budget % 60 == 0, "denominator")
            best[key] = min(best[key], 24-budget//60)
            return
        a = F[i][i]
        b = sum(F[i][j]*v[j] for j in range(i+1, 7))
        h = isqrt(budget//w[i])
        for z in range(-((h+b)//a), (h-b)//a+1):
            v[i] = z
            visit(i-1, budget-w[i]*(a*z+b)**2, key | ((z & 3) << (2*i)))

    visit(6, 24*60, 0)
    check(max(best) == 24 and min(best[1:]) == 2, "residue coverage")
    return best


def shifts():
    rows = []
    for masks, s in LIFTS:
        y = (s >> 6) & 63
        p = [(s & 63) ^ y ^ ((s >> 12) << 6), y, 0, 0, 0]
        check(tag(0, p[0]) ^ tag(1, p[1]) == s, "syndrome lift")
        rows.append([a+2*b for m, t in zip(masks, p)
                     for a, b in zip(digits(m), digits(phase(t)))])
    return list(zip(*rows))


def cases():
    cost, lift = tables(), shifts()
    twice = [2*pack(digits(phase(t))) for t in range(128)]
    check(len(set(twice)) == 128, "phase bijection")
    tests = []
    for a in product(range(-3, 4), repeat=4):
        q = 2*a[0]**2 + 3*(sum(x*x for x in a[1:]) + sum(a[1:])**2)
        if q >= 32:
            continue
        z = [sum(x*y for x, y in zip(a, row)) for row in lift]
        d = []
        for j in range(0, 35, 7):
            key = pack(z[j:j+7])
            d.append([cost[key ^ t] for t in twice])
        if q + sum(map(min, d)) < 32:
            tests.append((32-q, d))
    return tests


def single_cases(cost):
    # Check the whole action used to reduce ordered pairs of nonzero field digits.
    from itertools import product
    F = [0, 1, 14, 15, 22, 23, 24, 25]
    mul = multiply
    check(all((a ^ b) in F and mul(a,b) in F for a,b in product(F,repeat=2)), "subfield")
    xy = {x ^ mul(2,y):(x,y) for x,y in product(F,repeat=2)}
    check(len(xy)==64, "field basis")
    q = [(z//8) % 2 for z in cost]
    check(list(cost) == [0] + [8 if q[x] else 16 for x in range(1,64)]
          + [24] + [16 if q[x] else 8 for x in range(1,64)], "integral distances")
    reps = F[1:]+[mul(2,x) for x in F[1:]]
    pairs = set()
    for a,b,c,d in product(F,repeat=4):
        if mul(a,d) ^ mul(b,c) != 1:
            continue
        def apply(x,y):
            return mul(a,x) ^ mul(b,y) ^ mul(2,mul(c,x) ^ mul(d,y))
        t = [apply(*xy[i]) for i in range(64)]
        check(len(set(t))==64 and all(t[mul(u,i)] == mul(u,t[i])
              for i in range(64) for u in SLOPES), "slope action")
        p = [t[i & 63] + 64*(q[i] ^ q[t[i & 63]]) for i in range(128)]
        check(p[64] == 64 and all(cost[i]==cost[p[i]] and
              all(p[i ^ (1<<j)] == p[i] ^ p[1<<j] for j in range(7))
              for i in range(128)), "binary linear isometry")
        pairs.update((t[i],t[1]) for i in reps)
    check(pairs == set(product(range(1,64),repeat=2)), "pair coverage")
    normalized = [(tag(0, i+64*q[i]) ^ tag(1, 1+64*q[1]), q[1]<<18) for i in reps]
    normalized += [(tag(0,64) ^ tag(1,1+64*e), e<<18) for e in (0,1)]
    return normalized


def main():
    tests = cases()
    origin = [case for case in tests if case[0] == 32]
    check(len(origin) == 1, "origin")
    reps = single_cases(origin[0][1][0])
    with TemporaryDirectory() as work:
        exe = Path(work)/"fcc"
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                        "-march=native", "-fopenmp", str(HERE/"fcc.cpp"), "-o", str(exe)],
                       check=True)
        for layers, inputs in [(origin, reps), (tests, [])]:
            data = [len(layers), *(tag(a, t) for a in SLOPES for t in range(128))]
            for lim, rows in layers:
                data.extend([lim, *(w for row in rows for w in row)])
            data.extend([len(inputs), *(v for row in inputs for v in row)])
            print(f"Vertical displacement tests {len(layers)}, normalized pairs {len(inputs)}",
                  flush=True)
            subprocess.run([exe], input=" ".join(map(str, data)).encode(), check=True,
                           env=dict(os.environ, OMP_NUM_THREADS=os.getenv("OMP_NUM_THREADS","8")))
    target2 = Fraction(3**32, 5*2**40)
    delta2 = Fraction(8192, 27)
    check(delta2 < target2, "comparison")
    print(f"Maximum center density {sqrt(delta2):.12f}")
    print(f"Density ratio {sqrt(delta2/target2):.12f}")


if __name__ == "__main__":
    main()
