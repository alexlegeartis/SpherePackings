"""Optional second check of the univariate ray inequalities.

Uses a Laguerre recurrence and SymPy real-root isolation. Independent of
polynomial.py. This checks only the sign conditions listed below.
"""

import json
from functools import lru_cache
from math import factorial
from pathlib import Path

from sympy import Poly, symbols
from sympy import Rational as R

if not __debug__:
    raise RuntimeError("The checker requires assertions")

X = symbols("X")
PI = R(314159, 100000)
ROOT = Path(__file__).parent
D = {
    12: 729,
    13: 972,
    14: 768,
    15: 512,
    16: 256,
    17: 256,
    18: 192,
    19: 128,
    20: 64,
    21: 32,
    22: 12,
    23: 4,
}


@lru_cache(None)
def basis(n, i):
    if i == 0:
        return Poly(1, X, domain="QQ")
    a = R(n, 2)
    v = Poly((2 * (i - 1) + a - X) / (i - 1 + a), X) * basis(n, i - 1)
    if i > 1:
        v -= basis(n, i - 2) * R(i - 1, i - 1 + a)
    return v


def expand(n, z, dual=False):
    return sum(c * (-1 if dual and i % 2 else 1) * basis(n, i) for i, c in enumerate(z))


def strict(f, left, right=None):
    assert f.eval(left) > 0
    if isinstance(left, int) and left > 0:
        f = f.shift(left)
        if right is not None:
            right -= left
        left = 0
    assert not f.intervals(inf=left, sup=right), (left, right)


def load(path):
    return json.loads(path.read_text())


def prior(n):
    if n in [12, 16]:
        return R(D[n])
    d = load(ROOT / f"certificates/n{n}.json")
    a = expand(n, d["z"]).eval(0) + d["prices"][0] + R(d["forms"][0][0][0], 2 * (2**n - 1))
    b = expand(n, d["z"], True).eval(0)
    return (8 * PI / d["S"]) ** n * (b / a) ** 2


def check(path):
    d = load(path)
    n = d["n"]
    if path.name.startswith("n"):
        strict(expand(n, d["z"], True), 0)
        strict(-expand(n, d["z"]), d["S"] * (2 + R(d["width"], 100)))
        return 2
    s = d["s"]
    f = expand(n, d["f"])
    F = expand(n, d["f"], True)
    h = n + 4 if path.name.startswith("width") else n
    g = expand(h, d["g"])
    G = expand(h, d["g"], True)
    if path.name.startswith("odd"):
        strict(F, 4 * PI**2 / s if n == 28 else 0)
        strict(G, PI**2 / s * (R(D[n - 1], D[n]) if n <= 23 else 5 if n == 28 else 4))
        for sign in (-1, 1):
            strict(-(f + sign * g), 120 * s)
        for m in range(10, 120):
            assert (f + (-1) ** m * g).eval(s * m) < 0
        return 4
    if h == n:
        strict(F, 0)
        strict(G, 4 * PI**2 * R(d["level"], 1000) / s)
        strict(-f - g, 4 * s)
        strict(-f - R(121, 125) * g, 4 * s)
        p = f - g
    else:
        start = 4 * PI**2 * prior(n - 1) / (s * D[n])
        for a in [0, 1]:
            strict(F - G * Poly((a - R(1, n)) * X, X), start)
        for v in [0, R(4 * s, 25)]:
            strict(-f - g * Poly(v - X / n, X), 4 * s)
        p = f + g * Poly(X - X / n, X)
    strict(-p, 10 * s)
    e = Poly.from_list([R(d["cap"], 2**j * factorial(j)) for j in range(100, -1, -1)], X)
    strict(e - p, 4 * s, 10 * s)
    return 6


if __name__ == "__main__":
    for directory in ["integral", "rounding", "certificates"]:
        paths = sorted((ROOT / directory).glob("*.json"))
        assert len(paths) == {"integral": 15, "rounding": 20, "certificates": 10}[directory]
        print("PASS", directory, sum(map(check, paths)), "univariate sign intervals", flush=True)
