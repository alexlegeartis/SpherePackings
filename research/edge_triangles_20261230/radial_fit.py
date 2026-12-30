"""Adaptation of weighted_lines_20261230/refit.py including the common-edge cost."""

import math
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, ctx
from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from scipy.ndimage import maximum_filter1d


def rational(x):
    return Q(str(Fraction(float(x))))


def refit(
    fit,
    record,
    reference,
    degree,
    scale,
    margin,
    *,
    lattice=False,
    polish=None,
    bits=290,
):
    """Propose new coefficients. The exact proof is independent of this optimization."""
    n = record["dimension"]
    s = scale or float(Q(record["s0"]))
    k = record["plane"]
    R = float(Q(k["radius"]))
    m = len(k["powers"])
    blocks = [Matrix([list(map(Q, row)) for row in b]) for b in k["A"]]
    seed = Matrix([[Q(t)] for t in record["y"]]) / Q(record["mass"])
    norm = (seed.transpose() * blocks[0].inv() * seed)[0, 0]

    def array(a):
        return np.array(a.tolist(), dtype=float) / float(norm)

    even = array(sum(blocks if lattice else blocks[::2], Matrix(m, m)))
    odd = array(sum([] if lattice else blocks[1::2], Matrix(m, m)))
    L = np.linalg.cholesky(array(blocks[0]))
    start = np.linalg.solve(L, array(seed)[:, 0])
    unit = reference * math.exp(math.lgamma(1 + n / 2) - n / 2 * math.log(s / 8))
    ctx.prec = max(300, 2 * degree)
    proj = fit.Projector(n, degree, s, unit)
    size = degree + 1 + m + 2

    def surcharge(v):
        out = np.zeros_like(v)
        if record["prices"]:
            caps = {
                (a, k): (float(Q(t)), l) for a, k, t, l in record["profile"]["caps"]
            }
            r = (R - v) / (R - 1)
            for a, k, i, j, h, t, w in record["prices"]:
                C, L0 = caps[a, k]
                out += (
                    float(Q(w))
                    * C
                    * (2 - v) ** L0
                    * r**i
                    * (1 - r) ** j
                    * (r - float(Q(t))) ** h
                )
        return out / float(norm)

    def rows(points):
        # Positive points encode physical distances. Nonpositive points
        # encode the Fourier side, including the origin.
        out = np.zeros((len(points), size))
        for side in (0, 1):
            ids = np.flatnonzero(points <= 0 if side else points > 0)
            if not len(ids):
                continue
            t = abs(points[ids])
            basis, logs = proj.evaluate(t, side)
            out[ids, : degree + 1] = basis
            if side:
                continue
            mask = t < s * R
            v = t[mask] / s
            g = np.maximum(0, (R - v) / (R - 1))[:, None] ** np.array(k["powers"])
            factor = (2 if lattice else 4) * unit * np.exp(t[mask] / 2 - logs[mask])
            out[ids[mask], degree + 1 : -2] = (g @ L) * factor[:, None]
            out[ids[mask], -2] = (((g @ even) + v[:, None] * (g @ odd)) * g).sum(
                axis=1
            ) * factor + surcharge(v) * factor
        return out / np.linalg.norm(out, axis=1)[:, None]

    # Replace the scalar amplitude by a vector w, a mass v and a cost c.
    # The tangent inequalities 2 t.w - v |t|^2 <= c bound |w|^2 / v.
    model = fit.Model(proj, margin)
    h = model.solver
    h.deleteRows(h.getNumRow() - 2, np.arange(2, h.getNumRow(), dtype=np.int32))
    h.deleteCols(3, model.columns[-3:])
    model.columns = np.arange(size, dtype=np.int32)
    h.addVars(m + 2, np.r_[np.full(m, -50.0), 0.22, 0.0], np.full(m + 2, 50.0))
    h.changeColCost(size - 1, 1.0)

    def tangent(t):
        h.addRow(
            -math.inf,
            0.0,
            m + 2,
            model.columns[degree + 1 :],
            np.r_[2 * t, -(t @ t), -1.0],
        )

    for delta in np.r_[np.eye(m), -np.eye(m), np.zeros((1, m))]:
        tangent(start + 0.03 * delta)

    def mesh(r):
        def spread(x):
            return np.r_[
                np.interp(np.arange(r * degree + 1) / r, np.arange(degree + 1), x),
                np.geomspace(x[-1], 1e6, r * 3),
            ]

        a, b = proj.nodes
        return np.unique(
            np.r_[
                -spread(b),
                0.0,
                spread(a),
                np.linspace(s, s * R, r * 48),
                np.linspace(s, s * R, 2049 if r > 10 else 1),
            ]
        )

    samples = mesh(24)
    full = rows(samples)

    def separate(z):
        values = full @ z
        idx = np.flatnonzero(values == maximum_filter1d(values, 3))
        idx = idx[(idx > 0) & (idx + 1 < len(values))]
        idx = idx[samples[idx - 1] * samples[idx + 1] > 0]
        x = samples[idx]
        step = 0.55 * (samples[idx + 1] - samples[idx - 1])
        for _ in range(6):
            a, b, c = (rows(np.r_[x - step, x, x + step]) @ z).reshape(3, -1)
            x += (
                np.clip(0.5 * (a - c) / np.minimum(a + c - 2 * b, -1.0e-30), -1, 1)
                * step
            )
            x = np.where(x > 0, np.maximum(x, s), np.minimum(x, 0))
            step *= 0.13
        pts = np.r_[x, samples[idx], samples[0], samples[-1], 0, s, s * R]
        return pts, rows(pts)

    z = model.update(rows(mesh(4)))
    for it in range(145 if polish is None else 90):
        _, extra = separate(z)
        score = extra @ z
        w, v = z[degree + 1 : -2], z[-2]
        if w @ w / v - z[-1] > (1e-7 if polish is None else 3e-8):
            tangent(w / v)
        elif max(score) < -margin * (0.2 if polish is None else 0.1) or (
            polish is not None and it > 34 and max(score) < 1e-7
        ):
            break
        z = model.update(extra[score > -0.5 * margin])
    else:
        raise ArithmeticError("Separation did not converge.")

    if polish is not None:
        z = polish(z, proj, degree, m, rows, mesh, separate)
        w, v = z[degree + 1 : -2], z[-2]
    pol = proj.converter * arb_mat([[arb(x)] for x in proj.rotation @ z[: degree + 1]])
    coefficients = [
        Q((x.mid() * 2**bits).floor().unique_fmpz(), 2**bits) for x in pol.entries()
    ]
    y = Matrix([[rational(x * unit)] for x in L @ w])
    mass = rational(v * unit / float(norm))
    charge = (y.transpose() * blocks[0].inv() * y)[0, 0] / mass
    return dict(
        record,
        s0=str(rational(s)),
        C=str(charge),
        laguerre=list(map(str, coefficients)),
        y=list(map(str, y.entries())),
        mass=str(mass),
    )
