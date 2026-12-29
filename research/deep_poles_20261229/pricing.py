"""Recompute the cost of a candidate star and the best tangent mass at fixed prices.

Only discovery uses the prices. The independent proof starts with the stored
rational matrices and verifies the inequalities on the full domains.
"""

import argparse
from fractions import Fraction
from math import exp, fsum, isclose
from bisect import bisect_right

from catalog import HERE, read
from variable_poles_20261228 import verify as old


def number(x):
    return float(Fraction(str(x)))


def profile(w, v):
    x, y = ([number(t) for t in w[key]] for key in ("knots", "phi"))
    i = bisect_right(x, v - 1)
    if not 0 < i < len(x):
        raise ValueError("outside profile support")
    return y[i-1] + (v - 1 - x[i-1]) * (y[i] - y[i-1]) / (x[i] - x[i-1])


def price(w, star, pilot):
    """For Z = 0 return A, D with reduced payoff 2 A / M - D / M²."""
    h = old.gram_input(w["n"], star)
    n0, slope, square, _, _, z = old.pole(h, star)
    if z or "slope" in star:
        raise ValueError("only affine poles with fixed harmonic coefficients")
    n0, slope, square = map(number, (n0, slope, square))
    k = star["power"]
    cutoff = 1 / (2 - 2*float.fromhex(h["s0_hex"]))
    b = fsum(map(number, w["gegenbauer"]))
    ratio = max(1, exp(profile(w, cutoff)) / cutoff**k)
    charge = pilot["price"] * number(star["credit"]) * (ratio * b)**2
    weights = [(x**(-k), y) for x, y in pilot["nodes"] if 1 <= x < cutoff]
    a = fsum(y*q for q, y in weights)
    d = fsum(y*q*(n0 - (1-q)*(slope - (1-q)*square)) for q, y in weights) + charge
    if not (a > 0 and d > 0):
        raise ValueError("no interior maximum")
    return a, d


def demo(n):
    w = read(HERE / f"proofs/d{n}.json")
    pilot = read(HERE / f"prices{n}.json")
    star = max(w["stars"], key=lambda s: number(s["cost"]))
    a, d = price(w, star, pilot)
    optimum = d / a
    mass = number(star["mass"])
    if not isclose(optimum, mass, rel_tol=1e-10):
        raise ValueError("pricing discrepancy")
    print(f"{n}D  k={star['power']}  M={mass:.9f}  payoff={a*a/d:.9f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims", type=int, nargs="*")
    for dim in parser.parse_args().dims or [34, 35, 36]:
        demo(dim)
