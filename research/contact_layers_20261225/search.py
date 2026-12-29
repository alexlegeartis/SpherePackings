"""Numerical radial search for a fixed family of proven ball counts."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from nested_counts_37_20261225.search import solve, floats
from contact_layers_20261225.verify import kernel


from compact_profiles_20261212 import search as s
from scipy.optimize import linprog


def fit(n, j, c, X, F, m=0.01, d=19):
    """LP with sampled triangle constraints and stricter supporting planes of the PSD cones."""
    c = np.pad(c, (0, d + 1 - len(c)))
    b = X[j]

    def G(y):
        return s.geg(n, d, y)

    def phi(y):
        return np.interp(y - 1, X, F)

    y = X[-1] * (1 - np.linspace(1, 0, 53) ** 2)
    y = np.unique(np.r_[y, b, X, X[-1] * np.linspace(0, 0.42, 32)])
    i, h = np.triu_indices(len(y))
    U = 1 + y[i]
    W = 1 + y[h]
    rows = []
    rhs = []

    def add(A, B, v):
        rows.append(np.c_[A, B])
        rhs.append(v * np.ones(len(A)))

    for long in [1, 2]:
        T = np.maximum(1, (1 + b) / (W if long == 1 else U))
        take = (T * W < 1 + X[-1] + 1e-8) & ((T * U if long == 1 else T) < 1 + b + 1e-8)
        u, w, v = U[take], W[take], T[take]
        R = G((u + 1 - w) / 2 / np.sqrt(u)) * (1 - m)
        S = G((w + 1 - u) / 2 / np.sqrt(w)) * np.exp(phi(v * u) - phi(v * w))[:, None]
        H = G((w + u - 1) / 2 / np.sqrt(w * u)) * np.exp(phi(v) - phi(v * w))[:, None]
        if long == 1:
            for z in [S, S + H]:
                add(z, z * 0, -R @ c - 1e-7)
        else:
            add(R + S, H, -1e-7)
            add(R + S, H * 0, -1e-7)
    L = G(np.linspace(-1, 0.5, 5601))
    add(L, L * 0, -0.0003)
    Z = G(np.linspace(-1, 1 - 0.5 * (1 + b) / (1 + X[-1]), 5651))
    add(Z * 0, Z, -0.002)
    e = np.eye(d + 1)
    for l in np.geomspace(0.05, 500, 98):
        for sign in [1, -1]:
            add(sign * 2 * l * e, -e, c * l * l * 0.996)
    M = np.concatenate(rows)
    v = np.concatenate(rhs)
    V = np.maximum(1, np.maximum(np.max(abs(M), axis=1), abs(v)))
    obj = np.r_[-e[0], np.full(d + 1, np.exp(-F[j]) * 0.5 / c.sum())]
    res = linprog(
        obj,
        A_ub=M / V[:, None],
        b_ub=v / V,
        bounds=[(None, None) if t else (0, 0) for t in c] + [(0, None)] * (d + 1),
        options={"primal_feasibility_tolerance": 1e-9},
    )
    if not res.success:
        raise ValueError(res.message)
    l, z = np.split(res.x, 2)
    z = np.maximum(z, 0)
    l[c == 0] = 0
    return l, z


def candidate(n, codes, margin, degree=121):
    r = kernel(n)
    c, X, F = [floats(r[x]) for x in ("gegenbauer", "knots", "phi")]
    t = float(Fraction(r["s0"]))
    w, k = float(Fraction(r.get("w", [1])[0])), float(Fraction(r.get("k", 1)))

    independent = n in [9, 10, 11, 12, 16]
    if independent:
        l, z = fit(n, 30, c, X, F)

    def cap(v):
        h = np.exp(-np.interp(v - 1, X, F))
        factor = np.where(
            v - 1 > X[r.get("split", -1)] + 1e-10, 2 * w - k * k * h, 2 - h
        )
        if independent:
            factor = np.where(
                v - 1 > X[30] + 1e-10, 2 * l[0] - z.sum() / c.sum() * h, 2 - h
            )
        return np.where(v - 1 >= X[-1] - 1e-10, 0, h * factor / c.sum())

    taus = [1 / (2 * (1 - float(Fraction(row["cap"])))) for row in codes]
    counts = [row["count"] for row in codes]
    if n == 9:
        taus, counts = [1.003012**2], [373]
    extra = {}
    if independent:
        extra = dict(
            split=30,
            between=[str(Fraction(y)) for y in l],
            long=[str(Fraction(y)) for y in z],
        )
    z = solve(n, t, cap, X, taus, counts, d=degree, margin=margin)
    values = [str(Fraction(y)) for y in z]
    return dict(
        C=values[degree + 1],
        s0=r["s0"],
        laguerre=values[: degree + 1],
        costs=values[degree + 2 :],
        **extra
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    row = next(
        row
        for row in json.loads((HERE / "results.json").read_text())
        if row["dimension"] == args.dimension
    )
    result = candidate(
        args.dimension, row["codes"], float(row["margin"]), row.get("degree", 121)
    )
    with args.output.open("x") as out:
        out.write(json.dumps(result, indent=2) + "\n")
