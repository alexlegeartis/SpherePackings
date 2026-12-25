"""Numerical radial search with the supplied weighted neighborhoods.

All outputs need a separate verification. The proof does not import this file."""

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212.search import lag, lp
from weighted_stars_20261225 import moments, verify


# Adapt the nested_counts_37 cutting plane loop with one column and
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
        for tau, g0, g1, _ in counts:
            A = np.c_[
                A,
                -np.where(
                    take & (u < s0 * tau - 1e-10),
                    np.exp(np.minimum(u, 150) / 2)
                    * (g0 + (g1 - g0) * (tau - u / s0) / (tau - 1)),
                    0,
                ),
            ]
        return A / np.max(abs(A), axis=1, keepdims=True)

    last = 4 * d + 2 * n + 40

    def grid(k):
        end = np.geomspace(last, 6400, 65)
        return np.r_[
            edges,
            np.linspace(s0, s0 + 4, 20 * k, endpoint=False),
            np.linspace(np.sqrt(s0 + 4), np.sqrt(last), d * k, endpoint=False) ** 2,
            end,
            -(np.linspace(0, np.sqrt(last), d * k, endpoint=False) ** 2),
            -end,
        ]

    obj = np.ones(d + 1 + extra)
    add = lp(obj, np.r_[sign, np.zeros(extra)], margin, extra)

    X = np.unique(
        np.r_[grid(18), s0 * (1 + np.linspace(0, knots[-1], len(knots) * 180 + 1))]
    )
    A = rows(X)
    # One shared charge across all stars, with a small safety margin.
    budget = np.r_[np.zeros(d + 1), -0.9999, [row[3] for row in counts]]
    z = add(np.vstack([rows(grid(4)), -np.eye(len(obj))[d], budget]))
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


def candidate(n):
    r = verify.old.kernel(n)
    P, _, R, _, j, a, D, _ = verify.angular(n)
    c, X, F = [floats(r[x]) for x in ("gegenbauer", "knots", "phi")]
    B = sum(c)
    t = float(Fraction(r["s0"]))
    w, k2 = float(a), float(D)
    if n in (12, 16):
        src = verify.old.read(verify.old.HERE / "radial" / f"d{n}.json")
        k2 = sum(floats(src["long"])) / B
    elif "split" in r:
        k2 = float(Fraction(r["k"])) ** 2

    def cap(v):
        h = np.exp(-np.interp(v - 1, X, F))
        factor = np.where(v - 1 >= X[j] - 1e-10, 2 * w - k2 * h, 2 - h)
        return np.where(v - 1 >= X[-1] - 1e-10, 0, h * factor / B)

    template = verify.old.read(HERE / "proofs" / f"d{n}.json")
    terms = template["items"]
    counts = []
    for star in terms:
        data = verify.old.read(verify.cap_path(n, star["file"]))
        values = moments.allowance(data, star, n, P, R[-1])
        tau, g0, g1, loss = floats(map(str, values))
        counts.append([tau, g0, g1, loss * B**2 * np.exp(2 * np.interp(tau - 1, X, F))])

    d = len(template["laguerre"]) - 1
    z = solve(
        n,
        t,
        cap,
        X,
        np.array([c[0] for c in counts]),
        counts,
        d=d,
        margin=template["margin"],
    )
    template["laguerre"] = [str(Fraction(v)) for v in z[: d + 1]]
    template["C"] = str(Fraction(z[d + 1]))
    for term, cost in zip(terms, z[d + 2 :]):
        term["cost"] = str(Fraction(cost))
    return template


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = candidate(args.dimension)
    with args.output.open("x") as out:
        out.write(json.dumps(result, indent=2) + "\n")
