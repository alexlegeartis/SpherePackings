"""Numerical search for joint class certificates. Use verify_joint.py for proofs.

Arguments are n, radial degree, k, p, S, width in hundredths and output stem.
Set KM and KN for the class dimensions, POWER for the taper, OCC=1 for
the extra occupancy matrices, CANG=0 to omit the degree-two class form.
"""

import itertools
import math
import os
import sys
import time

import cvxpy as cp
import numpy as np
from scipy import ndimage

from export_joint import export

n, deg, k, p, S, width = map(int, sys.argv[1:7])
dest = sys.argv[7]
tau = width / 100
N = 2**n - 1
signs = (-1.0) ** np.arange(deg + 1)

km = int(os.getenv("KM", "3"))
kn = int(os.getenv("KN", "3"))
pw = int(os.getenv("POWER", "3"))
pc = int(os.getenv("CANG", "1"))
assert pc in (0, 1)
dim = km + kn + 1
d2 = km + kn

gap = 0.0
eps = float(os.environ.get("TOL", "1"))
total_t = time.time()
ref = math.pi ** (n / 2) / math.gamma(n / 2 + 1)
scale = (S / 8) ** (n / 2) / math.gamma(n / 2 + 1)
opt = ref / math.sqrt(
    {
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
        24: 1,
        25: 2,
        26: 3,
        27: 3,
        28: 2.25,
    }.get(n, 1)
)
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


def K(x, y, t, raw):
    return np.einsum("ij,ik,il->ijkl", angle(t), rad(x, raw), rad(y, raw)).reshape(len(x), -1)


def clrad(x, short):
    f = np.zeros((len(x), dim))
    if short:
        f[:, 1 : km + 1] = np.polynomial.chebyshev.chebvander(2 * x - 3, km - 1)
    else:
        z = (x - 2) / tau
        f[:, km + 1 :] = np.maximum(0, 1 - z[:, None]) ** pw * np.polynomial.chebyshev.chebvander(
            2 * z - 1, kn - 1
        )
    return f


def diag(x, short):
    f = clrad(x, short)
    h = f.copy()
    h[:, 0] = 1
    s0 = np.einsum("ij,ik->ijk", h, h).reshape(len(x), -1) / 2
    s0[:, 0] = 0
    s2 = np.einsum("ij,ik->ijk", f[:, 1:], f[:, 1:]).reshape(len(x), -1) * (x * x / 8)[:, None]
    return np.c_[s0, s2] if pc else s0


def joint(a, b, diff, tri):
    u, v = clrad(a, tri), clrad(b, False)
    s0 = np.einsum("ij,ik->ijk", u, v).reshape(len(a), -1)
    s2 = (
        np.einsum("ij,ik->ijk", u[:, 1:], v[:, 1:]).reshape(len(a), -1)
        * ((n * diff * diff - a * b) / (4 * (n - 1)))[:, None]
    )
    return np.c_[s0, s2] if pc else s0


def phi(x):
    t = (x - 2) / tau
    return (
        0.5
        * np.maximum(0, 1 - t[:, None]) ** (2 * pw)
        * np.stack([np.ones(len(t)), t * t, (t * (1 - t)) ** 2], axis=1)
    )


def tris(a):
    x, y, z = a.T
    r = f = u = 0
    for _ in range(3):
        b = 2 * (x + y) - z
        f = f + H(b)
        r = r + K(x, y, (x + y - z) / (2 * np.sqrt(x * y)), False)
        u = u + diag(b, False) + joint(z, b, x - y, True)
        x, y, z = y, z, x
    return r, f, u


def longs(a):
    x, y, v = a.T
    d = x + y - 2
    r = K(x, y, d * (1 - v) / (2 * np.sqrt(x * y)), True)
    h = joint(2 + d * v, 2 + d * (2 - v), x - y, False)
    return r, h / np.maximum((2 - x) * (2 - y), 0.001)[:, None]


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
    grids[:2] = [arch["g" + str(i)] for i in range(2)]
    grids[2] = np.unique(np.r_[grids[2], arch["g2"]])
    if "EXACT" in os.environ:
        grids = [arch["g" + str(i)] for i in range(5)]


def fit():
    tri, lng, x, y, xx = grids
    z = cp.Variable(deg + 1)
    sizes = [k + 1] + [k] * p
    mats = [cp.Variable((size, size), symmetric=True) for size in sizes]
    factors = np.array([0.001, 0.18, 2, 4, 5] + [4] * (p + 1)) * (2 ** ((16 - n) * 0.5)) * amp / 2.3
    c0 = np.sqrt(N / 6)
    coeff = cp.hstack([cp.vec(A[-k:, -k:], order="C") * factors[i] for i, A in enumerate(mats)])
    v = mats[0][0, 1:] * np.sqrt(factors[0]) * c0
    top = mats[0][0, 0] * c0**2
    cons = [signs @ z == 1] + [M >> 2e-8 * np.eye(t) for M, t in zip(mats, sizes)]

    extra = cp.Variable((dim, dim), symmetric=True)
    fac = np.array([0.5] + [0.5] * km + [0.09] * kn) * np.sqrt(amp / 23)
    G = cp.multiply(np.outer(fac, fac), extra)
    # Extra occupancy constraints. Reserve squares without a constant.
    blocks = []
    saves = []
    use_occ = int(os.getenv("OCC", "0"))
    assert not use_occ or kn >= 3
    for j in range(3 if use_occ else 0):
        F = np.zeros((dim, km + 1))
        F[1 : km + 1, :km] = np.eye(km)
        if j == 0:
            F[km + 1, -1] = 1.0
        if j == 1:
            F[km + 1 : km + 3, -1] = [0.5, 0.5]
        if j == 2:
            F[km + 1 : km + 4, -1] = [0.125, 0, -0.125]
        mT = cp.Variable((km + 1, km + 1), symmetric=True)
        ff = np.array([0.35] * km + [0.08, 0.24, 0.64][j : j + 1]) * np.sqrt(amp / 23)
        Bmat = cp.multiply(np.outer(ff, ff), mT)
        cons += [mT >> 1.0e-9 * np.eye(km + 1)]
        G = G + F @ Bmat @ F.T
        blocks.append(Bmat)
        saves.append(Bmat[-1, -1])
    savings = cp.hstack(saves) if use_occ else np.zeros(3)
    bc = cp.vec(G, order="C")
    cons += [extra >> 1.0e-9 * np.eye(dim)]
    if pc:
        c2 = cp.Variable((d2, d2), symmetric=True)
        fac2 = np.array([1.5] * km + [0.18] * kn) * np.sqrt(amp / 23)
        bc = cp.hstack([bc, cp.vec(cp.multiply(np.outer(fac2, fac2), c2), order="C")])
        cons += [c2 >> 1.0e-9 * np.eye(d2)]
    R, F, U = tris(tri)
    L, E = longs(lng)
    V, A, P = single(x)
    u = V @ v + A @ coeff + P @ z + diag(x, True) @ bc
    nr = (1 + np.amax(abs(P), axis=1)) ** -0.4
    cons += [
        ray(xx) @ z <= -(eps**0.5) * 4e-8,
        cp.multiply(nr, u) <= -eps * 4e-7,
        H(y) @ z + diag(y, False) @ bc - phi(y) @ savings <= -2e-8,
    ]
    factor = 2 ** ((16 - n) * 0.55) * amp / 2.3
    cons += [
        100 * (R @ coeff + F @ z + U @ bc) <= -eps * 1e-5 * factor,
        100 * (L @ coeff + E @ bc) <= -eps * 8e-6 * factor,
    ]
    prob = cp.Problem(cp.Minimize(cp.sum(z) + G[0, 0] / 2 + top / (2 * N)), cons)
    prob.solve(
        solver="CLARABEL",
        max_iter=200,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-10,
        static_regularization_constant=1e-9,
        iterative_refinement_max_iter=10,
    )
    if z.value is None:
        raise ValueError(prob.status)
    global savevals
    savevals = np.array([block.value for block in blocks]) if blocks else np.zeros((3, 1, 1))
    return prob.value * scale, z.value, bc.value, coeff.value, v.value, top.value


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
    I = loc[np.argsort(-f[loc])[:160]]
    x = x[I]
    f = f[I]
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
    for step in (3.0e-4, 2.0e-4, 8.0e-5, 3.0e-5, 1.5e-5, 6.0e-6, 4.0e-6):
        E = np.eye(3) * step
        left, right = [np.stack([fn(x + sign * h) for h in E], axis=1) for sign in (-1, 1)]
        g = (right - left) / (2 * step)
        diag = (right + left - 2 * f[:, None]) / step**2
        B = np.zeros((len(f), 3, 3))
        for i in range(3):
            B[:, i, i] = diag[:, i]
            for j in range(i):
                w = E[i] + E[j]
                q = ((fn(x + w) + fn(x - w) - 2 * f) / step**2 - diag[:, i] - diag[:, j]) / 2
                B[:, i, j] = q
                B[:, j, i] = q
        edge = ((x <= lower + 1e-8) & (g < 0)) | ((x >= lower + 1 - 1.0e-8) & (g > 0))
        B[edge] = 0
        B.transpose(0, 2, 1)[edge] = 0
        g[edge] = 0
        eig, U = np.linalg.eigh(-B)
        active = np.maximum(eig, np.maximum(eig[:, -1:], 0.0001) * 0.00001)
        d = np.einsum("ijk,ik->ij", U, np.einsum("ijk,ij->ik", U, g) / active)
        d /= np.maximum(1.0, np.max(np.abs(d), axis=1) / 0.03)[:, None]
        for rate in [1.0, 0.5, 0.1]:
            xx = np.clip(x + rate * d, lower, lower + 1)
            ff = fn(xx)
            flag = ff > f
            x[flag] = xx[flag]
            f[flag] = ff[flag]
    x[:, : 2 + int(tri)].sort(axis=1)
    return x, f


def improve(res, iteration):
    val, z, b, M, v, _top = res

    def tr(a):
        r, f, u = tris(a)
        return r @ M + f @ z + u @ b

    def lg(a):
        r, h = longs(a)
        return r @ M + h @ b

    def u(x):
        r, a, t = single(x)
        return r @ v + a @ M + t @ z + diag(x, True) @ b

    def tail(x):
        return H(x) @ z + diag(x, False) @ b - phi(x) @ savevals[:, -1, -1]

    def rayf(x):
        return ray(x) @ z

    def both(one, two):
        return tuple(np.concatenate(t) for t in zip(one, two))

    m = int(os.environ.get("DENSE", "42")) + (iteration % 4) * 4
    ext = [
        extrema3(tr, True, m),
        extrema3(lg, False, m),
        extrema1(u, 1, 2, 1601),
        extrema1(tail, 2, 2 + tau, 1001),
        both(extrema1(rayf, -mx, -gap, 6001), extrema1(rayf, S * (2 + tau), mx, 6001)),
    ]
    print(
        iteration,
        round(time.time() - total_t, 1),
        [len(q) for q in grids],
        val,
        "ratio",
        round(val / opt, 7),
        "exc",
        [f"{y.max():.2g}" for x, y in ext],
        "pars",
        np.round([b[0], np.max(abs(b[1 : dim * dim])), np.max(abs(b[dim * dim :]), initial=0)], 6),
        flush=True,
    )
    again = False
    for j, (x, y) in enumerate(ext):
        inc = x[y > 0]
        if len(inc):
            grids[j] = np.unique(np.round(np.concatenate([grids[j], inc]), 12), axis=0)
            again = True
    return again


def search():
    for iteration in range(int(os.environ.get("ITER", "22"))):
        res = fit()
        params = {"T": savevals} if int(os.getenv("OCC", "0")) else {}
        np.savez(
            dest,
            **params,
            z=res[1],
            b=res[2],
            M=res[3],
            v=res[4],
            top=res[5],
            val=res[0],
            conf=[n, deg, k, p, S, width, km, kn, pw, pc],
            **{"g" + str(i): g for i, g in enumerate(grids)},
        )
        if not improve(res, iteration):
            break

    export(dest, pad=float(os.getenv("PAD", "0")))


if __name__ == "__main__":
    search()
