"""Exact algebraic and one-variable checks. Use replay.py for the triangle tests."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Polynomial

HERE = Path(__file__).resolve().parent
X = Polynomial([0, 1])
N = 65535
URBAN = Q(1543379222455306696868543764, 68813760717989879482273658625)
TABLE = Q(224283516313014, 10**16)
CLAIM = "82c991f56390dbe9083b9163a86c0c925a5df91d8416f0357606e2df7d346ae2"
FLAT = "a05af2fc39ead65feeb05539b95a7535a15cbc4bd2750a8ca08bb22faf678005"
REFIT = "5e865751b0fbb0be4062d884b3b8ad5ddb5fac5fcd7ce3e904ae7c7b152a165b"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, digest):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, f"Unexpected data in {path}")
    return json.loads(data)


def density(z, g):
    q = sum(z[::2]) - sum(z[1::2])
    require(q > 0, "Q(0) must be positive")
    return Q(256, factorial(8)) * (sum(z) + Q(g, 2 * N)) / q


def extract(doc):
    """The diagonal and the bottom principal block are the only local inputs."""
    cap, = doc["caps"]
    require(doc["sigma"] == "16" and doc["unit"] == 10**22 and doc["h"] == 1
            and doc["shares"] == "flat" and cap["m"] == 2, "model parameters")
    blocks = [Matrix([r[1:] for r in doc["G"][0][1:]])]
    blocks.extend(Matrix(b) for b in doc["G"][1:])
    even, odd = blocks[:2]
    for j in range(2, len(blocks)):
        if j % 2:
            odd += blocks[j]
        else:
            even += blocks[j]
    return dict(B=blocks[0].tolist(), even=even.tolist(), odd=odd.tolist(),
                C=cap["C"], f=cap["f"], T=doc["T"], e=doc["e"],
                diamond=doc["diamond"], z=doc["z"])


def flat(sp2):
    folder = sp2 / "followup/general16/flat"
    doc = read(folder / "claim.json", FLAT)
    old = read(folder / "z.json", REFIT)
    require(density(old, doc["G"][0][0][0]) == URBAN, "reference density")
    return doc


def eliminate(a):
    """Return the last pivot, requiring every pivot to be positive."""
    n = a.nrows()
    require(n and a == a.transpose(), "empty or asymmetric block")
    a = a.tolist()
    for i in range(n):
        require(a[i][i] > 0, f"nonpositive Gram pivot {i}")
        for j in range(i + 1, n):
            t = a[j][i] / a[i][i]
            for k in range(i + 1, n):
                a[j][k] -= t * a[i][k]
    return a[-1][-1]


def positive_definite(b, c, g):
    n = len(c)
    require(len(b) == n and all(len(row) == n for row in b), "block shape")
    return eliminate(Matrix([row + [v] for row, v in zip(b, c)] + [c + [g]]))


def dyadic(word):
    mantissa, exponent = word.split("p")
    places = len(mantissa.split(".")[1])
    return Q(int(mantissa.replace(".", ""), 16)) * Q(2)**(int(exponent) - 4*places)


def projection(doc):
    cap, = doc["caps"]
    data = cap["cap"]
    cutoff = dyadic(data["s0_hex"])
    radius = 1 + (Q(doc["T"]) - 1) / Q(cap["f"])
    require(data["dim"] == 16 and 1 - 1/(2*radius) <= cutoff, "projection cutoff")

    def value(words):
        return sum(map(dyadic, words))

    b = value(data["b"]["b11"])
    require(b > 0 and cap["rho"] > 0, "projection scale")
    m = [[value(a) for a in row] for row in data["G"][0]["entries"]]
    block = Matrix([row + [0] for row in m] + [[0]*len(m) + [b]])
    eliminate(block)
    w = Matrix(cap["W"])
    eliminate(Matrix(cap["C"]) * cap["rho"] - w * block * w.transpose())


def laguerre(z):
    # [s^k] L_j^7(s)/L_j^7(0) = (-1)^k binom(j,k) 7!/(7+k)!
    return Polynomial([
        Q((-1)**k * factorial(7) * sum(comb(j, k) * z[j] for j in range(k, len(z))),
          factorial(k + 7))
        for k in range(len(z))
    ])


def cover(b, depth=0):
    """Positive Bernstein controls certify a leaf. Subdivide exactly at 1/2."""
    require(b[0] > 0 and b[-1] > 0, "nonpositive endpoint")
    if min(b) > 0:
        return 1
    require(depth < 70, "subdivision inconclusive")
    n = len(b) - 1
    left, right = [], []
    for i in range(n + 1):
        # The i-th row has denominator 2^i. Clear all at once by 2^n.
        left.append(b[0] << (n - i))
        right.append(b[-1] << (n - i))
        b = [v + w for v, w in zip(b, b[1:])]
    return cover(left, depth + 1) + cover(right[::-1], depth + 1)


def positive(p, lo, hi=None):
    """Bernstein form on [lo, hi] or on a compactification of [lo, infinity)."""
    ray = hi is None
    scale = 64 if ray else hi - lo
    require(scale > 0 and p.degree() >= 0, "empty interval or zero polynomial")
    a = [int(x) for x in p(lo + scale * X).numer().coeffs()]
    n = len(a) - 1
    # Multiply all controls by n!. On the ray use x=u/(1-u) and
    # multiply through by (1-u)^n, giving sum a_i u^i (1-u)^(n-i).
    b = [v * factorial(j) * factorial(n - j) for j, v in enumerate(a)]
    if not ray:
        b = [sum(comb(i, j) * b[j] for j in range(i + 1)) for i in range(n + 1)]
    return cover(b)


def quadratic(v, m):
    require(len(v) == len(m) and all(len(row) == len(v) for row in m), "form size")
    return sum(a * b * m[i][j] for i, a in enumerate(v) for j, b in enumerate(v))


def diagonals(local, c):
    t, f = Q(local["T"]), Q(local["f"])
    cut = Q(2009, 2000)
    end = 1 + (t - 1) / f
    require(1 < cut < end < t and 8 * t < 13, "diagonal partition")
    x = (X - 1) / (t - 1)
    w = 1 - x
    v = [Polynomial([1]), 2*x - 1]
    while len(v) < max(len(c), len(local["C"])):
        v.append(2 * v[1] * v[-1] - v[-2])
    a = v[:len(local["C"])]
    u = [w * q for q in v[:len(c)]]
    d = sum(q * k for q, k in zip(u, c))
    d += (quadratic(u, local["even"]) + X * quadratic(u, local["odd"])) / 2
    proj = w * (1 - f*x)**2 * quadratic(a, local["C"])
    overlap = local["diamond"] * 10**7 * 540**2 * w * (1 - ((X - 1) / (cut - 1))**6)
    return [(1, cut, d + proj + overlap), (cut, end, d + proj), (end, t, d)]


def verify(local, proof, base=False):
    c, z, g = proof["c"], proof["z"], proof["g"]
    require(c and z and all(type(v) is int for v in [g, *c, *z]), "integer input")
    ceiling = Q(str(Fraction(proof["upper"])))
    if not base:
        pivot = positive_definite(local["B"], c, g)
        require(pivot <= 1, "origin cost exceeds the next integer")
        print("Positive Gram pivots including final pivot in (0,1]")
    q = laguerre([(-1)**j * v for j, v in enumerate(z)])
    p = laguerre(z)
    ratio = density(z, g)
    require(0 < ratio < ceiling < URBAN and ceiling < TABLE, "density comparison")
    print("Exact upper bound", ratio)
    print("Fourier ray", positive(q, 0))
    h = N * p(16*X)
    stop = Q(local["T"])
    if not base:
        stop = 4 + 2 * Q(local["e"])
        change = N * laguerre(local["z"])(16*X) - h
        print("Long-edge comparison", positive(change, Q(local["T"]), stop))
    print("Tail ray", positive(-h, stop))
    # On the short interval the ratio of successive terms after degree
    # 101 is at most 13/102. Either sign of the diagonal is allowed.
    lower = Polynomial([Q(8**j, factorial(j)) for j in range(101)])
    upper = lower + Q(8**101, factorial(101)) * X**101 / (1 - Q(13, 102))
    for lo, hi, d in diagonals(local, c):
        counts = [positive(-h - d * b, lo, hi) for b in (lower, upper)]
        print("Diagonal", lo, hi, *counts)
    print("Base" if base else "Replacement", "density ceiling", proof["upper"])
    return ratio


def run(doc, replacement):
    local = extract(doc)
    require(Q(8, 5) <= Q(doc["T"]) < Q(13, 8)
            and 0 < doc["neck"] <= 25000
            and Q(doc["neck"], 10**6) <= Q(doc["e"]) <= Q(1, 25)
            and 0 < doc["diamond"] <= 10**9, "share or overlap parameter")
    for block in doc["G"]:
        eliminate(Matrix(block))
    projection(doc)
    print("Gram and projection checks passed")
    g, *c = doc["G"][0][0]
    original = verify(local, dict(c=c, z=doc["z"], g=g, upper=doc["claim"]), base=True)
    improved = verify(local, replacement)
    require(Q(str(Fraction(replacement["upper"]))) < original, "no improvement")
    print("PASS algebraic and one-variable checks. Triangle tests require replay.py.")
    return improved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path, help="match the projection and reference bound")
    args = parser.parse_args()
    doc = read(HERE / "claim.json", CLAIM)
    if args.sp2:
        require(doc["caps"][0]["cap"] == flat(args.sp2)["caps"][0]["cap"], "projection mismatch")
        print("Matched Urban's projection and exact density", URBAN)
    run(doc, json.loads((HERE / "origin.json").read_bytes()))


if __name__ == "__main__":
    main()
