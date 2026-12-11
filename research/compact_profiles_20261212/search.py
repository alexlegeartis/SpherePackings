"""Numerical discovery from the frozen initial Delsarte polynomials.

The output is a candidate. Proof replay is separate and does not import this file.
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.ndimage import maximum_filter

HERE = Path(__file__).resolve().parent


def geg(n, d, t):
    t = np.asarray(t)
    g = [np.ones_like(t), t]
    for l in range(1, d):
        g.append(((2 * l + n - 2) * t * g[-1] - l * g[-2]) / (l + n - 2))
    return np.stack(g, axis=-1)


def slope(n, c):
    d = len(c) - 1
    T = np.linspace(-1.0, 0.48, 5001)
    V = geg(n, d, T) @ c
    i = np.flatnonzero((V == maximum_filter(V, size=3)) & (T < 0.46))[-1]
    t = minimize_scalar(
        lambda x: -(geg(n, d, x) @ c),
        bounds=(T[i] - 0.001, T[i] + 0.001),
        method="bounded",
        options=dict(xatol=1e-10),
    ).x
    l = 2e-5
    a, b, e = geg(n, d, np.array([t - l, t, t + l]))
    return t, (e - a) / (2 * l), -((a + e - 2 * b) @ c) / l**2


def adjust(n, c, weight):
    """Penalize the linearized position of the rightmost internal maximum."""
    _, p, h = slope(n, c)
    d = len(c) - 1
    T = np.linspace(-1, 0.5, 1001)
    U = np.linspace(-1, 0.5, 10001)
    G = geg(n, d, U)
    sc = np.maximum.accumulate(c)[1:]
    o = sc * (1 / c.sum() + weight * p[1:] / h)
    for j in range(21):
        A = geg(n, d, T)[:, 1:] * sc
        norm = np.maximum(1, np.max(abs(A), axis=1))
        r = linprog(
            o,
            A_ub=A / norm[:, None],
            b_ub=-1 / norm,
            bounds=(0, None),
            method="highs-ds",
            options={
                "dual_feasibility_tolerance": 1e-9,
                "primal_feasibility_tolerance": 1e-10,
            },
        )
        if not r.success:
            raise ValueError(r.message)
        q = np.r_[1.0, r.x * sc]
        V = G @ q
        y = U[(V == maximum_filter(V, size=3)) & (V > -10)]
        dx = 0.00017
        for _ in range(4):
            a, b, f = geg(n, d, np.array([y - dx, y, y + dx])) @ q
            y = np.clip(
                y
                + dx
                * np.clip(0.5 * (a - f) / np.minimum(a + f - 2 * b, -1e-20), -1, 1),
                -1,
                0.5,
            )
            dx *= 0.13
        E = geg(n, d, y)
        val = E @ q
        T = np.r_[T, y]
        if max(val) < 1e-6:
            break
    if max(val) > 0.000003:
        z = np.linalg.lstsq(E[:, 1:] * q[1:], -val, rcond=1e-14)[0]
        if z.min() < -0.9:
            raise ValueError("shift")
        q[1:] *= 1 + z
    q[0] -= 5e-6
    q /= q[0]
    return q


def design(n, c, N=44, safety=0.0009):
    """Interpolate a convex majorant of the sampled isosceles requirements."""
    d = len(c) - 1

    def Q(t):
        return geg(n, d, t) @ c

    y = np.linspace(0, 1, 1001)
    V = Q((1 - y) / 2)
    i = np.flatnonzero((V == maximum_filter(V, size=5)) & (y > 0.05))[0]
    R = minimize_scalar(
        lambda t: -Q((1 - t) / 2),
        bounds=(y[i] - 0.01, y[i] + 0.01),
        method="bounded",
        options=dict(xatol=1e-12),
    ).x
    R = round(R * 0.9975, 7)
    Z = R * (1 - np.linspace(1, 0, N + 1) ** 2)
    Y = (1 - Z) / 2
    A = np.sqrt(1 + Z) / 2
    need = np.log(np.maximum(1e-50, -2 * Q(A) / Q(Y)))
    hh = [0.0]
    for i in range(1, len(Z)):
        hh.append(
            max(
                need[i] + safety,
                (
                    hh[-1]
                    + (hh[-1] - hh[-2]) * (Z[i] - Z[i - 1]) / (Z[i - 1] - Z[i - 2])
                    if i > 1
                    else 0
                ),
            )
        )
    phi = np.array(hh)
    phi[-1] += 3
    return c, Z, phi


def lag(n, d, s):
    r = np.empty((d + 1, len(s)))
    r[0] = 1
    r[1] = 1 - s / (n / 2)
    for k in range(1, d):
        r[k + 1] = ((2 * k + n / 2 - s) * r[k] - k * r[k - 1]) / (k + n / 2)
    return r.T


def lp(obj, eq, margin, extra):
    h = highspy.Highs()
    N = len(obj)
    for k, v in [
        ("output_flag", False),
        ("threads", 1),
        ("presolve", "off"),
        ("small_matrix_value", 1e-12),
        ("dual_feasibility_tolerance", 1e-10),
        ("primal_feasibility_tolerance", 1e-10),
        ("ipm_optimality_tolerance", 1e-11),
    ]:
        h.setOptionValue(k, v)
    h.addVars(
        N, np.r_[np.full(N - extra, -np.inf), np.zeros(extra)], np.full(N, np.inf)
    )
    h.changeColsCost(N, np.arange(N, dtype=np.int32), obj)
    h.addRow(1.0, 1.0, N, np.arange(N, dtype=np.int32), eq)

    def add(A):
        M = len(A)
        h.addRows(
            M,
            np.full(M, -np.inf),
            np.full(M, -margin),
            M * N,
            np.arange(0, M * N, N, dtype=np.int32),
            np.tile(np.arange(N, dtype=np.int32), M),
            A.ravel(),
        )
        h.setOptionValue("solver", "ipm")
        h.setOptionValue("run_crossover", "off")
        h.run()
        if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError(h.getModelStatus())
        z = np.array(h.getSolution().col_value)
        mask = np.r_[
            0, np.array(h.getSolution().row_value[1:]) < -max(1e-5, margin * 100)
        ].astype(np.int32)
        drop = np.flatnonzero(mask).astype(np.int32)
        h.deleteRows(len(drop), drop)
        return z

    return add


def solve(n, s0, cap, knots, d=121, margin=2e-8):
    """Iterate the normalized radial LP with cuts near local maxima."""
    counted = n in (9, 16)
    extra = 2 if counted else 1
    tau, M = {9: (1.003012**2, 373), 16: (500 / 499, 7724)}.get(n, (1.0, 1))
    edges = s0 * (1 + knots)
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
        if counted:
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
            np.r_[s0 * tau, edges] if counted else edges,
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
        R = rows(np.r_[t, X[ix], edges, X[-1], X[0], [s0 * tau] if counted else []])
        V = R @ z
        if V.max() < -margin * 0.25:
            return z
        z = add(R[V >= -margin * 0.55])
    raise ValueError("iteration limit")


def candidate(n, weight):
    seed = json.loads((HERE / "seeds.json").read_text())[str(n)]
    c, X, F = design(n, adjust(n, np.array(seed["c"]), weight))

    def cap(v):
        t = v - 1
        h = np.exp(-np.interp(t, X, F))
        return np.where(t >= X[-1] - 1e-10, 0, h * (2 - h) / c.sum())

    z = list(map(Fraction, solve(n, seed["s0"], cap, X)))
    cost = z.pop() if n in (9, 16) else Fraction(0)
    C = z.pop()
    knots = list(map(Fraction, X))
    phi = list(map(Fraction, F))
    # Restore exact convexity after binary64 roundoff.
    for i in range(2, len(phi)):
        phi[i] = max(
            phi[i],
            phi[i - 1]
            + (phi[i - 1] - phi[i - 2])
            * (knots[i] - knots[i - 1])
            / (knots[i - 1] - knots[i - 2]),
        )
    return dict(
        dimension=n,
        s0=str(Fraction(seed["s0"])),
        C=str(C),
        count_cost=str(cost),
        gegenbauer=list(map(str, map(Fraction, c))),
        knots=list(map(str, knots)),
        phi=list(map(str, phi)),
        laguerre=list(map(str, z)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int)
    parser.add_argument(
        "output", type=Path, help="New output file for an unverified candidate"
    )
    parser.add_argument("--weight", type=float)
    args = parser.parse_args()
    weights = {
        r["dimension"]: float(r["weight"])
        for r in json.loads((HERE / "results.json").read_text())
    }
    if args.dimension not in weights:
        parser.error("choose 9–23 or 25–48")
    result = candidate(
        args.dimension, weights[args.dimension] if args.weight is None else args.weight
    )
    with args.output.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print("Unverified candidate written to", args.output)
