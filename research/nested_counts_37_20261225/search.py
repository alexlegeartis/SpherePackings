"""Numerical radial search for a fixed family of proven ball counts."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212.search import lp, lag


# Extend the compact-profile cutting plane loop by one column and
# one breakpoint per code. A negative argument denotes a Fourier row.
def solve(n, s0, cap, knots, taus, counts, d=121, margin=2e-8):
    """Iterate the normalized radial LP with cuts near local maxima."""
    extra = 1 + len(taus)
    edges = s0 * np.r_[1 + knots, taus]
    sign = (-1.0) ** np.arange(d + 1)

    def rows(x):
        u = np.abs(x)
        A = lag(n, d, u)
        # Negative grid coordinates represent constraints on the Fourier side.
        mask = x < s0 - 0.01
        A[mask] *= -sign
        rhs = np.zeros(len(x))
        take = (~mask) & (u < 7 * s0)
        rhs[take] = np.exp(u[take] / 2) * cap(u[take] / s0)
        A = np.c_[A, -rhs]
        for tau, M in zip(taus, counts):
            A = np.c_[
                A,
                -np.where(
                    take & (u < s0 * tau - 1e-10), np.exp(np.minimum(u, 150) / 2) / M, 0
                ),
            ]
        return A / np.max(abs(A), axis=1, keepdims=True)

    l = 4 * d + 2 * n + 40

    def grid(k):
        end = np.geomspace(l, 6400, 65)
        return np.r_[
            edges,
            np.linspace(s0, s0 + 4, 20 * k, endpoint=False),
            np.linspace(np.sqrt(s0 + 4), np.sqrt(l), d * k, endpoint=False) ** 2,
            end,
            -np.linspace(0, np.sqrt(l), d * k, endpoint=False) ** 2,
            -end,
        ]

    obj = np.ones(d + 1 + extra)
    add = lp(obj, np.r_[sign, np.zeros(extra)], margin, extra)

    X = np.unique(
        np.r_[grid(18), s0 * (1 + np.linspace(0, knots[-1], len(knots) * 180 + 1))]
    )
    A = rows(X)
    z = add(np.vstack([rows(grid(4)), -np.eye(len(obj))[d]]))
    for rnd in range(23):
        vals = A @ z
        ix = np.where((vals[1:-1] > vals[:-2]) & (vals[1:-1] >= vals[2:]))[0] + 1
        ix = ix[(X[ix - 1] * X[ix + 1] > 0)]
        t = X[ix].copy()
        dx = (X[ix + 1] - X[ix - 1]) / 2
        for step in range(4):
            B = rows(np.r_[t - dx, t, t + dx]).reshape(3, len(t), -1)
            w = B @ z
            scale = np.linalg.norm(B, axis=2)
            p, r, q = w / scale
            shift = np.where(
                p + q < 2 * r,
                np.clip(0.5 * (p - q) / np.minimum(p + q - 2 * r, -1e-50), -1.0, 1.0),
                0,
            )
            t += dx * shift
            dx *= 0.1
        R = rows(np.r_[t, X[ix], edges, X[-1], X[0]])
        V = R @ z
        if V.max() < -margin * 0.25:
            return z
        z = add(R[V >= -margin * 0.55])
    raise ValueError("iteration limit")


def floats(xs):
    return np.array([float(Fraction(v)) for v in xs])


def candidate(codes):
    r = json.loads(
        (HERE.parent / "two_shells_20261225/certificates/d37.json").read_text()
    )
    c, X, F = [floats(r[x]) for x in ("gegenbauer", "knots", "phi")]
    t = float(Fraction(r["s0"]))
    w, k = float(Fraction(r["w"][0])), float(Fraction(r["k"]))

    def cap(v):
        h = np.exp(-np.interp(v - 1, X, F))
        factor = np.where(v - 1 > X[r["split"]] + 1e-10, 2 * w - k * k * h, 2 - h)
        return np.where(v - 1 >= X[-1] - 1e-10, 0, h * factor / c.sum())

    taus = [1 / (2 * (1 - float(Fraction(row["cap"])))) for row in codes]
    counts = [row["count"] for row in codes]
    z = solve(37, t, cap, X, taus, counts, margin=6e-9)
    values = [str(Fraction(y)) for y in z]
    return dict(C=values[122], s0=r["s0"], laguerre=values[:122], costs=values[123:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    codes = json.loads((HERE / "result.json").read_text())["codes"]
    result = candidate(codes)
    with args.output.open("x") as out:
        out.write(json.dumps(result, indent=2) + "\n")
