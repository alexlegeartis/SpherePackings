"""Exploratory column generation for Urban's cyclic bound. NOT a verification."""

import csv
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import ndimage

if len(sys.argv) != 8:
    raise SystemExit(
        "usage: find_cyclic.py n Laguerre_degree width_of_matrix half_angular_degree S tau_percent output_stem"
    )

n, deg, k, p, S, width = map(int, sys.argv[1:7])
dest = sys.argv[7]
if not 13 <= n <= 48:
    raise SystemExit("Reference determinants for search are set for ranks 13 through 48.")
tau = width / 100
N = 2**n - 1
signs = (-1.0) ** np.arange(deg + 1)
ell = (tau / (2 + tau)) ** 2
num = min(80, int(n * (1 - ell) / (1 - n * ell))) if n * ell < 1 else 80
gap = 0
eps = float(os.environ.get("TOL", "1"))
total_t = time.time()
ref = math.pi ** (n / 2) / math.gamma(n / 2 + 1)
scale = (S / 8) ** (n / 2) / math.gamma(n / 2 + 1)
with Path(__file__).with_name("scope.csv").open() as records:
    targets = {
        int(row["n"]): Fraction(row["record_gram_determinant_qmin4"])
        for row in csv.DictReader(records)
    }
opt = ref / math.sqrt(targets[n])
amp = opt / scale


def lag(x):
    a = np.empty((len(x), deg + 1))
    a[:, 0] = 1
    a[:, 1] = 1 - x / (n / 2)
    for j in range(1, deg):
        a[:, j + 1] = ((2 * j + n / 2 - x) * a[:, j] - j * a[:, j - 1]) / (j + n / 2)
    return a


def H(x):
    t = S * x
    return (2 * N * np.exp(-0.5 * t))[:, None] * lag(t)


def ray(x):
    a = lag(abs(x))
    a[x <= 0] *= -signs
    return a / np.max(np.abs(a), axis=1)[:, None]


def rad(x, raw=False):
    a = np.polynomial.chebyshev.chebvander(2 * x - 3, k - 1)
    if not raw:
        a *= (2 - x)[:, None]
    return a


def angle(t):
    a = [np.ones(len(t)), t]
    for j in range(1, 2 * p):
        a.append(((2 * j + n - 2) * t * a[-1] - j * a[-2]) / (j + n - 2))
    return np.array(a[::2]).T


def w(a):
    t = (2 - a) / tau
    return np.array([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3]).T


def chi(x):
    return np.maximum(0, 1 - (x - 2) / tau) ** 2


def K(x, y, t, raw):
    return np.einsum("ij,ik,il->ijkl", angle(t), rad(x, raw), rad(y, raw)).reshape(len(x), -1)


def tris(a):
    x, y, z = a.T
    r = 0
    f = 0
    u = 0
    for _ in range(3):
        b = 2 * (x + y) - z
        f = f + H(b)
        r = r + K(x, y, (x + y - z) / (2 * np.sqrt(x * y)), False)
        u = u - chi(b)[:, None] * w(z)
        x, y, z = y, z, x
    return r, f, u


def longs(a):
    x, y, v = a.T
    d = x + y - 2
    r = K(x, y, d * (1 - v) / (2 * np.sqrt(x * y)), True)
    h = chi(2 + d * v) * chi(2 + d * (2 - v))
    return r, h / np.maximum((2 - x) * (2 - y), 0.01)


def single(x):
    u = rad(x)
    return u, np.tile(np.einsum("ij,ik->ijk", u, u).reshape(len(x), -1) / 2, (1, p + 1)), H(x)


def cheb(m):
    return (1 - np.cos(np.linspace(0, np.pi, m))) / 2


def samples(m, tri):
    xi = 1 + cheb(m)
    if tri:
        ids = np.array(list(itertools.combinations_with_replacement(range(m), 3)))
        return xi[ids], ids, (m, m, m)
    i, j = np.triu_indices(m)
    q = cheb((m + 1) // 2)
    ij = np.array([i, j]).T.repeat(len(q), axis=0)
    inds = np.c_[ij, np.tile(np.arange(len(q)), len(i))]
    return np.c_[xi[ij], q[inds[:, 2]]], inds, (m, m, len(q))


mx = deg * 4 + 120
grids = [
    samples(9, True)[0],
    samples(9, False)[0],
    np.unique(np.r_[1 + cheb(80), 2 - tau * cheb(15)]),
    2 + tau * cheb(38),
    np.r_[
        -(np.linspace(np.sqrt(gap), np.sqrt(mx), deg * 5) ** 2),
        np.linspace(np.sqrt(S * (2 + tau)), np.sqrt(mx), deg * 4) ** 2,
        np.geomspace(mx, 1900, 10),
        -np.geomspace(mx, 1900, 10),
    ],
]
if "START" in os.environ:
    arch = np.load(os.environ["START"])
    grids = [arch["g" + str(i)] for i in range(5)]


# Optional shell diagnostics. The reference constants below only condition the optimization.
mode = os.environ.get("SHELL_PROBE", "")
if mode and (n not in [15, 16, 23] or mode not in ["mass", "spread", "energy"]):
    raise ValueError("SHELL_PROBE supports mass, spread and energy in ranks 15, 16, 23.")
if mode:
    print("Exploratory objective only. No density certificate will be exported.", flush=True)
    reference = {15: 1282, 16: 2160, 23: 46575}[n]
    lam = N * amp / reference * 0.1


def W(x):
    delta = 3 / 16
    return np.maximum(0, (1 + delta - x) / delta)


def single_objective(x):
    if mode == "mass":
        return -lam * W(x)
    if mode == "spread":
        return lam * W(x) * 24 * (x - 1)
    return 0


def energy(x, y, a):
    return 2 * lam / reference * W(x) * W(y) * (1 - np.cos(4 * np.pi * (x + y - a)))


def triangle_objective(points):
    if mode != "energy":
        return 0
    x, y, a = points.T
    return energy(x, y, a) + energy(y, a, x) + energy(a, x, y)


def pair_objective(points):
    if mode != "energy":
        return 0
    x, y, v = points.T
    a = 2 + (x + y - 2) * v
    return energy(x, y, a) / np.maximum((2 - x) * (2 - y), 0.01)


def fit():
    tri, lng, x, y, xx = grids
    z = cp.Variable(deg + 1)
    pars = cp.Variable(7, nonneg=True)
    b, d, g = pars[0], pars[1], pars[2]
    h = pars[3:]
    sizes = [k + 1] + [k] * p
    mats = [cp.Variable((size, size), symmetric=True) for size in sizes]
    factors = np.array([0.001, 0.18, 2, 4, 5] + [4] * (p + 1)) * (2 ** ((16 - n) * 0.5)) * amp / 2.3
    c0 = np.sqrt(N / 6)
    coeff = cp.hstack([cp.vec(A[-k:, -k:], order="C") * factors[i] for i, A in enumerate(mats)])
    v = mats[0][0, 1:] * np.sqrt(factors[0]) * c0
    top = mats[0][0, 0] * c0**2
    cons = ([signs @ z >= 0, signs @ z <= 50] if mode else [signs @ z == 1]) + [
        M >> eps * 2e-8 * np.eye(t) for M, t in zip(mats, sizes)
    ]
    R, F, U = tris(tri)
    L, E = longs(lng)
    V, A, P = single(x)
    u = V @ v + A @ coeff + P @ z - b + single_objective(x)
    nr = (1 + np.amax(abs(P), axis=1)) ** -0.4
    cons += [
        ray(xx) @ z <= -eps * 4e-8,
        cp.multiply(nr, u) <= -eps * 4e-7,
        H(y) @ z - d * chi(y) <= -eps * 3e-7,
    ]
    factor = 2 ** ((16 - n) * 0.55) * amp / 2.3
    cons += [
        100 * (R @ coeff + F @ z + U @ h + triangle_objective(tri)) <= -eps * 1e-5 * factor,
        100 * (L @ coeff + E * g + pair_objective(lng)) <= -eps * 8e-6 * factor,
    ]
    a = np.arange(1, num + 1)
    comb = a * (a - 1) / 2
    sel = x >= 2 - tau - 1e-12
    cons += [a * d - comb * g - b <= -eps * 3e-7]
    # The numerical search samples multiplicities. The checker verifies all of them.
    cons += [
        cp.reshape(u[sel], (sum(sel), 1), order="C")
        + cp.reshape(w(x[sel]) @ h, (sum(sel), 1), order="C") @ a[None, :]
        - cp.reshape(g, (1, 1), order="C") @ comb[None, :]
        <= -eps * 4e-7
    ]
    objective = cp.sum(z) + b + top / (2 * N)
    if mode:
        objective -= amp * (signs @ z)
    prob = cp.Problem(cp.Minimize(objective), cons)
    prob.solve(
        solver="CLARABEL",
        max_iter=150,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-10,
        static_regularization_constant=1e-9,
        iterative_refinement_max_iter=10,
    )
    if z.value is None:
        raise ValueError(prob.status)
    result = prob.value * scale
    if mode:
        result = prob.value * N / lam
        if mode == "spread":
            result /= 24
        if mode == "energy":
            result *= reference
        if mode == "mass":
            result = -result
    return result, z.value, pars.value, coeff.value, v.value, top.value


def extrema1(fun, a, b, q):
    xx = np.linspace(a, b, q)
    val = fun(xx)
    i = np.where(val == ndimage.maximum_filter1d(val, 3))[0]
    x = xx[i]
    step = xx[1] - xx[0]
    for _ in range(7):
        l = np.maximum(a, x - step)
        r = np.minimum(b, x + step)
        y, u, v = fun(np.r_[x, l, r]).reshape(3, -1)
        t = np.clip(
            x + step * np.clip((u - v) / np.minimum(2 * (u + v - 2 * y), -1e-30), -1, 1), a, b
        )
        X = np.array([x, l, r, t])
        x = X[np.argmax([y, u, v, fun(t)], axis=0), np.arange(len(x))]
        step *= 0.2
    return x, fun(x)


def extrema3(fn, tri, m):
    x, ix, shape = samples(m, tri)
    a = np.full(shape, -np.inf)
    f = np.concatenate([fn(u) for u in np.array_split(x, len(x) // 3000 + 1)])
    a[tuple(ix.T)] = f
    loc = np.flatnonzero(f >= ndimage.maximum_filter(a, size=3)[tuple(ix.T)])
    indices = loc[np.argsort(-f[loc])[:160]]
    x = x[indices]
    f = f[indices]
    lower = np.array([1.0, 1.0, float(tri)])
    for step in np.geomspace(0.04, 1e-6, 26):
        for j in range(3):
            l = x.copy()
            r = x.copy()
            l[:, j] = np.maximum(lower[j], x[:, j] - step)
            r[:, j] = np.minimum(lower[j] + 1, x[:, j] + step)
            u, v = fn(np.vstack([l, r])).reshape(2, -1)
            t = x.copy()
            t[:, j] = np.clip(
                x[:, j] + step * np.clip((u - v) / np.minimum(2 * (u + v - 2 * f), -1e-30), -1, 1),
                lower[j],
                lower[j] + 1,
            )
            for y, q in ((l, u), (r, v), (t, fn(t))):
                ok = q > f
                x[ok] = y[ok]
                f[ok] = q[ok]
    x[:, : 2 + int(tri)].sort(axis=1)
    return x, f


def improve(res, iteration):
    val, z, b, M, v, _top = res

    def tr(a):
        r, f, u = tris(a)
        return r @ M + f @ z + u @ b[3:] + triangle_objective(a)

    def lg(a):
        r, h = longs(a)
        return r @ M + h * b[2] + pair_objective(a)

    def u(x):
        r, a, t = single(x)
        return r @ v + a @ M + t @ z - b[0] + single_objective(x)

    def extra(x):
        a = np.arange(num + 1)
        return u(x) + np.max((w(x) @ b[3:])[:, None] * a - (a * (a - 1) / 2) * b[2], axis=1)

    def tail(x):
        return H(x) @ z - b[1] * chi(x)

    def rayf(x):
        return ray(x) @ z

    def both(one, two):
        return tuple(np.concatenate(t) for t in zip(one, two))

    m = int(os.environ.get("DENSE", "42")) + (iteration % 4) * 4
    ext = [
        extrema3(tr, True, m),
        extrema3(lg, False, m),
        both(extrema1(u, 1, 2, 1601), extrema1(extra, 2 - tau, 2, 1001)),
        extrema1(tail, 2, 2 + tau, 1001),
        both(extrema1(rayf, -mx, -gap, 6001), extrema1(rayf, S * (2 + tau), mx, 6001)),
    ]
    print(
        iteration,
        round(time.time() - total_t, 1),
        [len(q) for q in grids],
        val,
        "probe" if mode else "ratio",
        mode if mode else round(val / opt, 7),
        "exc",
        [f"{y.max():.2g}" for x, y in ext],
        "pars",
        np.round(b[:3], 6),
        flush=True,
    )
    again = False
    for j, (x, y) in enumerate(ext):
        inc = x[y > 0]
        if len(inc):
            grids[j] = np.unique(np.round(np.concatenate([grids[j], inc]), 12), axis=0)
            again = True
    return again


for iteration in range(int(os.environ.get("ITER", "22"))):
    res = fit()
    np.savez(
        dest,
        z=res[1],
        b=res[2],
        M=res[3],
        v=res[4],
        top=res[5],
        val=res[0],
        **{"g" + str(i): g for i, g in enumerate(grids)},
    )
    if not improve(res, iteration) and iteration >= 9:
        break


def export(path, n, S, w, k, pad=0.00005):
    a = np.load(path)
    c = np.array(a["b"])
    c[0] += pad
    r = []
    for j, M in enumerate(a["M"].reshape(-1, k, k)):
        if j == 0:
            M = np.block([[a["top"].reshape(1, 1), a["v"][None, :]], [a["v"][:, None], M]])
        M = (M + M.T) / 2
        e = np.linalg.eigvalsh(M)[0]
        if e < 1e-12:
            M = M + (1e-12 - e) * np.eye(len(M))
        r.append(M)

    def quant(x):
        if np.isscalar(x):
            return round(float(x) * 10**16)
        return [quant(v) for v in x]

    return {"n": n, "S": S, "width": w, "z": quant(a["z"]), "prices": quant(c), "forms": quant(r)}


if mode:
    raise SystemExit(0)

prefix = Path(dest)
candidate = export(prefix.with_suffix(".npz"), n, S, width, k)
prefix.with_suffix(".json").write_text(json.dumps(candidate) + "\n")
