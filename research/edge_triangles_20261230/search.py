"""Optional numerical search. The proof checker has no optimizer dependencies."""

import argparse
import csv
import json
import math
import time
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

import clarabel
import edge
import numpy as np
from edge import PREVIOUS as folder
from edge import count, layers
from flint import arb, arb_mat, ctx
from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from radial_fit import refit
from scipy import sparse
from scipy.ndimage import maximum_filter
from scipy.signal import find_peaks

T = folder.parent / "natural_upper_20261230"
with (T / "bounds-1-96.csv").open() as stream:
    old = {int(r["n"]): r for r in csv.DictReader(stream)}


def rat(x):
    return Q(str(Fraction(float(x))))


def mat(M):
    return Matrix([[rat(t) for t in row] for row in M])


def unpack(x, m):
    i, j, u = packed(m)
    y = np.zeros((m, m))
    y[i, j] = x / u
    y[j, i] = x / u
    return y


def pack(y):
    i, j, u = packed(len(y))
    return y[i, j] * u


def blocks(s, X):
    o = s.d + 1
    for m in [s.m + 1] + [s.m] * s.L:
        p = m * (m + 1) // 2
        yield unpack(X[o : o + p], m)
        o += p


@lru_cache(None)
def jac(n, k):
    D = np.array([(2 * i + n - 2) * comb(i + n - 3, i) / (n - 2) for i in range(k + 1)])
    j = np.arange(k)
    a = np.sqrt((j + n - 2) * (j + 1) / ((2 * j + n - 2) * (2 * j + n)))
    J = np.diag(a, 1) + np.diag(a, -1)
    return np.sqrt(D), np.eye(k + 1), J, J @ J


def search(n, h):
    """Find a short squared zonal polynomial and validate the spherical bound."""
    c = 1 - 0.5 / float(h)
    opts = []
    until = 60
    for k in range(1, 60):
        b, I, J, U = jac(n, k)
        if k > until:
            return min(opts)
        for l in [0, 1]:
            H = J - c * I + l * (U - c * J)
            if np.linalg.eigvalsh(H[:-1, :-1])[-1] <= 1e-10:
                continue
            w = np.linalg.solve(H[:-1, :-1], b[:-1])
            val = w @ b[:-1]
            if val > 0:
                u = b[:-1] * w
                a = [round(x * 1e25 / u.max()) for x in u]
                try:
                    v = count(n, h, l, a)
                    opts.append((v, l, a))
                except AssertionError:
                    pass
        if opts:
            until = min(until, k + 1)
    raise RuntimeError(n, h)


def channels(n, p, R, shape, mult=400):
    """Turn a rational table of cap estimates into polynomial majorants."""
    m0 = mult * 3 // 4
    m1 = int(R * mult) - mult // 4
    tab = {}
    for i in range(m1, m0 - int((R - 1) * mult / 4) - 2, -1):
        cand = search(n + 1, Q(i, mult))
        tab[i] = min(cand, tab.get(i + 1, cand))

    @lru_cache(None)
    def cap(a0, k0):
        W = layers(p, a0, k0, m1 - m0)
        H = [
            sum((x - y) * tab[j + 1 - i][0] for j, x, y in zip(range(m0, m1), W, W[1:]))
            for i in range(1 + (m1 - m0) // 4)
        ]
        bounds = []
        for a in range(int(0.08 * n), int(0.24 * n)):
            v = max(float(y) / (1 - 4 * (i + 1) / mult) ** a for i, y in enumerate(H))
            bounds.append((v * 0.79**a, v, a))
        _, _, L = min(bounds)
        C = max(y / (1 - Q(4 * (i + 1), mult)) ** L for i, y in enumerate(H))
        return str(C), L

    return {
        "m": mult,
        "tab": {str(i): [l, w] for i, (v, l, w) in tab.items()},
        "caps": [cap(a, k) for *_, a, k in shape],
    }


def ge(n, d, t):
    g = [np.ones_like(t), t]
    for j in range(1, d):
        g.append(((2 * j + n - 2) * t * g[-1] - j * g[-2]) / (j + n - 2))
    return np.stack(g, axis=1)


def cheb(k):
    return 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, k))


def packed(m):
    j, i = np.tril_indices(m)
    return i, j, np.where(i == j, 1.0, np.sqrt(2.0))


class Fit:
    """Scaled Laguerre coordinates and packed symmetric blocks."""

    def __init__(self, n, m, p, step, R, d, L, s, fit, lattice=False):
        self.lattice = lattice
        self.n = n
        self.m = m
        self.p = p
        self.step = step
        self.R = R
        self.d = d
        self.s = s
        self.L = L
        self.ind = np.arange(1 + self.L) * (1 + int(lattice))
        scope = "lattice" if lattice else "general"
        name = T / scope / f"n{n}.json"
        if name.exists() and "kernel" in (v := json.loads(name.read_bytes())):
            c = np.array([float(Q(x)) for x in v["kernel"]["gegenbauer"]])[
                :: 1 + int(lattice)
            ]
        else:
            t = np.linspace(0, 0.5, 301) if lattice else np.linspace(-1, 0.5, 1001)
            from scipy.optimize import linprog

            H = ge(n, self.ind[-1], t)[:, self.ind[1:]]
            sc = 1 / np.maximum(np.abs(H).max(axis=1), 1.0e-10)
            r = linprog(
                np.ones(self.L),
                A_ub=H * sc[:, None],
                b_ub=-sc,
                options={"primal_feasibility_tolerance": 1e-8},
            )
            assert r.success
            c = np.r_[1, r.x]
        self.b = c.sum()
        self.sc = np.maximum.accumulate(np.r_[c, np.zeros(self.L + 1)])[: self.L + 1]
        self.sc[0] = 1.0
        self.upper = float(old[n][scope + "_upper"])
        self.unit = self.upper * math.exp(
            math.lgamma(1 + n / 2) - n / 2 * math.log(self.s / 8)
        )
        ctx.prec = 256
        self.proj = fit.Projector(n, d, self.s, self.unit)
        self.nt = (m + 1) * (m + 2) // 2 + self.L * m * (m + 1) // 2
        self.w = d + 1 + self.nt
        self.i, self.j, self.fac = packed(m)
        i, j, _u = packed(m + 1)
        self.mapping = np.r_[np.flatnonzero(i > 0), np.arange(len(i), self.nt)]
        self.zero = np.flatnonzero((i == 0) & (j > 0))

        self.t = time.monotonic()

    def vec(self, r):
        return np.polynomial.chebyshev.chebvander(2 * r**self.step - 1, self.m - 1)

    def mat(self, f, g):
        return (f[:, self.i] * g[:, self.j] + g[:, self.i] * f[:, self.j]) * (
            0.5 * self.fac
        )

    def batch(self, x, y, t, fa, fb):
        G = ge(self.n, self.ind[-1], t)[:, self.ind] * self.sc
        if not self.lattice:
            G[:, 1::2] *= np.sqrt(x * y)[:, None]
        return np.einsum("ij,ik->ijk", G, self.mat(fa, fb))

    def points(self, k):
        a, b = self.proj.nodes

        def grid(x):
            return np.r_[
                np.interp(np.arange(k * self.d + 1) / k, np.arange(self.d + 1), x),
                np.geomspace(x[-1], 1e6, k * 2),
            ]

        return np.unique(
            np.r_[
                grid(a),
                -grid(b),
                self.s * (1 + cheb(k * 5) * (self.R - 1)),
                np.linspace(-b[0], 0, k + 1),
            ]
        )

    def configure(self):
        self.count = len(self.shape)
        self.i0, self.i1, self.i2, self.r0, self.a0, self.k0 = (
            np.array(self.shape).reshape(-1, 6).T
        )
        self.C0, self.L0 = (
            np.array([[float(Q(c)), l] for c, l in self.profile["caps"]])
            .reshape(-1, 2)
            .T
        )
        self.w += self.count

    def charge(self, v, w, r):
        return (
            self.price(r)
            * (1 - (v + w)[:, None] / 2) ** self.a0
            * (v - w)[:, None] ** (2 * self.k0)
        )

    def price(self, r):
        a = r[:, None]
        return a**self.i0 * (1 - a) ** self.i1 * (a - self.r0) ** self.i2 * self.scale

    def rows3(self, u, tri, original=False):
        """Return the cyclic or long-edge inequality after removing the taper."""
        a, b, c = u.T
        x = self.R - (self.R - 1) * a
        y = self.R - (self.R - 1) * a * b
        F = self.vec(a)
        G = self.vec(a * b)
        xy = np.sqrt(x * y)
        if tri:
            z = self.R - (self.R - 1) * a * b * c
            H = self.vec(a * b * c)
            A = self.batch(x, y, (x + y - z) / (2 * xy), F, G)
            A += self.batch(
                x, z, (x + z - y) / (2 * np.sqrt(x * z)), F, H * c[:, None] ** self.p
            )
            A += self.batch(
                y,
                z,
                (y + z - x) / (2 * np.sqrt(y * z)),
                G,
                H * (b * c)[:, None] ** self.p,
            )
        else:
            hi = (x + y - self.R) / (2 * xy)
            t = hi * c if self.lattice else (hi + 1) * c - 1
            A = self.batch(x, y, t, F, G)
        A = A.reshape(len(x), -1)
        norm = np.linalg.norm(A, axis=1)[:, None]
        if original:
            return A / norm
        if tri:
            A = np.column_stack(
                [
                    A,
                    -(
                        self.charge(a, a * b, a * b * c)
                        + c[:, None] ** self.p * self.charge(a, a * b * c, a * b)
                        + (b * c)[:, None] ** self.p * self.charge(a * b, a * b * c, a)
                    ),
                ]
            )
        else:
            A = np.column_stack([A, np.zeros((len(a), self.count))])
        return A / norm

    def radial(self, t):
        Z = np.zeros((len(t), self.w))
        for j in (0, 1):
            ids = np.where((t <= 0) if j else (t > 0))[0]
            if not len(ids):
                continue
            x = abs(t[ids])
            A, wt = self.proj.evaluate(x, j)
            Z[ids, : self.d + 1] = A
            if not j:
                id1 = x < self.s * self.R
                v = x[id1] / self.s
                a = (self.R - v) / (self.R - 1)
                g = self.vec(a) * a[:, None] ** self.p
                fac = (
                    self.unit
                    / ((1 + int(self.lattice)) * self.b)
                    * np.exp(x[id1] / 2 - wt[id1])
                )
                r = ids[id1]
                Z[np.ix_(r, self.d + 1 + self.zero)] = np.sqrt(2) * g * fac[:, None]
                sc = self.sc / self.b
                Q = np.ones((len(v), len(sc)))
                if not self.lattice:
                    Q[:, 1::2] = v[:, None]
                Z[np.ix_(r, self.d + 1 + self.mapping)] = np.einsum(
                    "ij,ik->ijk", Q * sc[None, :], self.mat(g, g) * fac[:, None]
                ).reshape(len(r), -1)
                if self.count:
                    Z[r, self.w - self.count :] = (
                        self.price(a)
                        * (self.C0 * (2 - v[:, None]) ** self.L0)
                        * (fac / self.b)[:, None]
                    )
        return Z / np.linalg.norm(Z, axis=1)[:, None]


def refine(self, z, tri, k, points=False):
    """Find angular maxima numerically on the faces, edges and interior."""
    A = cheb(k)
    P = np.stack(np.meshgrid(A, A, A, indexing="ij"), axis=-1).reshape(-1, 3)

    def fn(x):
        return self.rows3(x, tri, original=points) @ z

    vals = np.concatenate(
        [fn(P[i : i + 5000]) for i in range(0, len(P), 5000)]
    ).reshape(k, k, k)
    idx = (vals == maximum_filter(vals, 3)) & (vals > -1e-2)
    x = P[idx.ravel()]
    if not len(x):
        x = P[[vals.argmax()]]
    if len(x) > 380:
        x = x[np.argsort(-fn(x))[:380]]
    if not tri:
        r = cheb(250)
        for t in (0.0, 1.0):
            for b in (0.0, 1.0):
                side = np.stack([r, r * 0 + b, r * 0 + t], 1)
                vals = fn(side)
                x = np.vstack([x, side[vals == maximum_filter(vals, 3)]])
        a, b = np.meshgrid(cheb(39), cheb(39))
        c = a * 0
        face = np.stack([a, b, c], axis=-1).reshape(-1, 3)
        vv = fn(face).reshape(a.shape)
        x = np.vstack([x, face[(vv == maximum_filter(vv, 3)).ravel()]])

    if not tri and not self.lattice:
        # Cover the full negative interval independently of the moving cap.
        R = self.R
        i, j = np.triu_indices(35)
        r = cheb(35)
        a, b = r[i], r[j]
        va, vb = R - (R - 1) * a, R - (R - 1) * b
        sq = np.sqrt(va * vb)
        t = -cheb(210)
        V = self.mat(self.vec(a), self.vec(b))
        G = ge(self.n, self.ind[-1], t) * self.sc
        O = G[:, 1::2]
        E = G[:, ::2]
        M = V @ z[: len(self.mapping)].reshape(len(self.ind), -1).T
        Y = M[:, ::2] @ E.T + (M[:, 1::2] * sq[:, None]) @ O.T
        Y /= np.linalg.norm(V, axis=1)[:, None] * np.sqrt(
            (E**2).sum(axis=1)[None, :] + (O**2).sum(axis=1)[None, :] * sq[:, None] ** 2
        )
        W = np.full((35, 35, len(t)), -np.inf)
        W[i, j, :] = Y
        ix, iz = np.where((Y == maximum_filter(W, 3)[i, j]) & (Y > -2.0e-4))
        if len(ix):
            jj = np.argsort(-Y[ix, iz])[:320]
            ix = ix[jj]
            iz = iz[jj]
            x = np.vstack(
                [
                    x,
                    np.stack(
                        [
                            b[ix],
                            a[ix] / np.maximum(b[ix], 1.0e-14),
                            (1 + t[iz]) / (1 + (va[ix] + vb[ix] - R) / (2 * sq[ix])),
                        ],
                        1,
                    ),
                ]
            )
    x = x.copy()
    f = fn(x)
    lower = np.zeros(3)
    for step in np.geomspace(0.025, 1e-5, 10):
        for j in range(3):
            l = x.copy()
            r = x.copy()
            l[:, j] = np.maximum(lower[j], x[:, j] - step)
            r[:, j] = np.minimum(lower[j] + 1, x[:, j] + step)
            u, v = fn(np.vstack([l, r])).reshape(2, -1)
            t = x.copy()
            t[:, j] = np.clip(
                x[:, j]
                + step
                * np.clip((u - v) / np.minimum(2 * (u + v - 2 * f), -1e-30), -1, 1),
                lower[j],
                lower[j] + 1,
            )
            for y, q in ((l, u), (r, v), (t, fn(t))):
                ok = q > f
                x[ok] = y[ok]
                f[ok] = q[ok]
    for step in (3.0e-4, 8.0e-5, 3.0e-5, 1.5e-5, 6.0e-6):
        E = np.eye(3) * step
        left, right = [
            np.stack([fn(x + sign * h) for h in E], axis=1) for sign in (-1, 1)
        ]
        g = (right - left) / (2 * step)
        diag = (right + left - 2 * f[:, None]) / step**2
        B = np.zeros((len(f), 3, 3))
        for i in range(3):
            B[:, i, i] = diag[:, i]
            for j in range(i):
                w = E[i] + E[j]
                q = (
                    (fn(x + w) + fn(x - w) - 2 * f) / step**2 - diag[:, i] - diag[:, j]
                ) / 2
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
    a = self.rows3(x, tri, original=points)
    return (x if points else a), a @ z


T0 = np.array([[1.0, 0, 0], [-1, 2, 0], [1, -8, 8]])


def base(n, fit, lattice=False):
    """Recover the previous witness in the coordinates of the conic search."""
    r = json.loads(
        (folder / ("lattice" if lattice else "general") / f"n{n}.json").read_bytes()
    )
    q = r["plane"]
    R = float(Q(q["radius"]))
    p, g, _ = q["powers"]
    g -= p
    d = len(r["laguerre"]) - 1
    s = Fit(n, 3, p, g, R, d, len(q["A"]) - 1, float(Q(r["s0"])), fit, lattice)
    a = np.array([[[float(Q(t)) for t in row] for row in m] for m in q["A"]])
    c = float(Q(r["mass"])) * 4 * s.b**2 / s.unit
    u = np.linalg.inv(T0)
    terms = (u.T @ a @ u) * c / s.sc[:, None, None]
    y = u.T @ np.array([float(Q(t)) for t in r["y"]]) * 2 * s.b / s.unit
    M = np.empty((4, 4))
    M[1:, 1:] = terms[0]
    M[0, 0] = float(Q(r["C"])) / s.unit
    M[0, 1:] = y
    M[1:, 0] = y
    ctx.prec = 512
    v = s.proj.converter.solve(
        arb_mat([[arb(Q(t))] for t in r["laguerre"]]), algorithm="approx"
    )
    v = np.linalg.solve(s.proj.rotation, np.array(v.entries(), float))
    X = np.concatenate([v, pack(M)] + [pack(m) for m in terms[1:]])
    return s, X, r, c


def run(n, choice, beta, mar, iterations, fit, *, lattice=False, profiles=channels):
    """Add successive radial and angular cuts to a proximal conic problem."""
    s, X0, rec, _ = base(n, fit, lattice)
    m = s.m
    s.count = 0

    theta = np.linspace(0, 1, 601)
    slack = s.radial(s.s * (1 + theta * (s.R - 1))) @ X0
    ix = find_peaks(slack)[0]
    root = (
        1 - theta[ix[slack[ix] > -0.00001][0]] if np.any(slack[ix] > -0.00001) else 0.34
    )
    p = s.p
    s.shape = [] if not choice else [(2, 6, 2, float(root), 0, 0), (2, 6, 0, 0, 0, 0)]
    if choice == 1:
        for a, b in [(12, 0), (0, 8)]:
            s.shape.extend(
                [
                    (2, 6, 2, float(root), a, b),
                    (2, 6, 0, 0, a, b),
                    (p, 2, 2, float(root), a, b),
                    (p, 0, 0, 0, a, b),
                ]
            )
    s.profile = (
        profiles(n, p, Q(rec["plane"]["radius"]), s.shape) if s.shape else {"caps": []}
    )
    s.configure()
    s.scale = np.ones(s.count)
    X0 = np.r_[X0, s.scale * 0]
    if s.count:
        w = s.radial(s.s * (1 + theta * (s.R - 1)))
        s.scale = 1 / np.max(
            w[:, -s.count :] / np.linalg.norm(w[:, : -s.count], axis=1)[:, None], axis=0
        )
        s.scale = np.minimum(s.scale, 5e5 / np.max(s.price(theta) / s.scale, axis=0))
    N = s.w
    k = s.d + 1
    obj = np.zeros(N)
    obj[:k] = s.proj.objective
    obj[k] = 1
    eq = np.zeros(N)
    eq[:k] = s.proj.normalization
    X0 /= X0 @ eq
    print("start", obj @ X0, flush=True)
    X = X0.copy()
    sizes = [m + 1] + [m] * s.L
    reg = np.concatenate(
        [np.where(i == j, 1.0, 0.0) for size in sizes for i, j, _ in [packed(size)]]
    )

    samples = np.unique(np.r_[s.points(22), np.linspace(s.s, s.s * s.R, 2000)])
    full = s.radial(samples)
    ind = np.r_[k + s.mapping, np.arange(N - s.count, N)]
    A = np.empty((0, len(ind)))
    U = cheb(5)
    pts = np.stack(np.meshgrid(U, U, U, indexing="ij"), axis=-1).reshape(-1, 3)
    B = np.vstack([s.rows3(pts, 1), s.rows3(pts, 0)])
    F = full[:0]
    F0 = np.vstack(
        [
            s.radial(np.array([s.s, 0, samples[0], samples[-1]])),
            -np.r_[s.proj.objective, np.zeros(s.nt + s.count)],
        ]
    )
    t = time.monotonic()
    for it in range(iterations):
        y = X[ind]
        G, a = refine(s, y, True, min(43, 26 + it))
        H, b = refine(s, y, False, min(58, max(32, s.ind[-1] + 4) + it))
        v = full @ X
        idx = np.flatnonzero(v == maximum_filter(v, 3))
        idx = idx[(idx > 0) & (idx + 1 < len(v))]
        idx = idx[samples[idx - 1] * samples[idx + 1] > 0]
        w = samples[idx]
        step = 0.55 * (samples[idx + 1] - samples[idx - 1])
        for r in range(6):
            lft, cen, rgt = (s.radial(np.r_[w - step, w, w + step]) @ X).reshape(3, -1)
            w += step * np.clip(
                0.5 * (lft - rgt) / np.minimum(lft + rgt - 2 * cen, -1e-40), -1, 1
            )
            w = np.where(w > 0, np.maximum(w, s.s), np.minimum(w, 0))
            step *= 0.13
        ff = s.radial(np.r_[w, samples[idx], s.s, 0, samples[0], samples[-1]])
        pr = ff @ X
        if it == 0:
            F0 = np.vstack(
                [F0, ff[: len(w)], s.radial(s.s * (1 + cheb(23) * (s.R - 1)))]
            )
        print(
            it,
            round(time.monotonic() - t, 1),
            round(obj @ X, 8),
            [f"{q:.3g}" for q in (max(a), max(b), max(pr), np.linalg.norm(X - X0))],
            len(A),
            len(F),
            flush=True,
        )
        if it > 4 and max(max(a), max(b)) < -0.16 * mar and max(pr) < -6e-9:
            break
        if it >= 18 and max(max(a), max(b)) < 2.0e-6 and max(pr) < 1.0e-7:
            break
        A = np.vstack(
            [
                A[A @ y > -1.3e-6],
                G[a > (-0.4 * mar if it else -6e-5)],
                H[b > (-0.4 * mar if it else -6e-5)],
            ]
        )
        F = np.vstack([F[F @ X > -1.2e-7], ff[pr > (-2.5e-8 if it else -2e-4)]])
        ker = np.vstack([B, A])
        rad = np.vstack([F0, F, -obj, -np.eye(N)[N - s.count :]])
        T = sparse.csr_matrix(
            (ker.ravel(), np.tile(ind, len(ker)), np.arange(len(ker) + 1) * len(ind)),
            shape=(len(ker), N),
        )
        mat = sparse.vstack(
            [
                sparse.csr_matrix(eq[None, :]),
                sparse.csr_matrix(rad),
                T,
                -sparse.eye(s.nt, N, k, format="csr"),
            ],
            format="csc",
        )
        rhs = (
            np.r_[1, np.full(len(rad), -1.6e-8), np.full(len(ker), -mar), -reg * 1e-9]
            - mat @ X0
        )
        rhs[len(rad) - s.count] = -0.96 + obj @ X0
        rhs[len(rad) - s.count + 1 : len(rad) + 1] = 0
        cones = [
            clarabel.ZeroConeT(1),
            clarabel.NonnegativeConeT(len(rad) + len(ker)),
        ] + [clarabel.PSDTriangleConeT(size) for size in sizes]
        st = clarabel.DefaultSettings()
        st.max_threads = 1
        st.verbose = False
        st.max_iter = 140
        st.tol_feas = 2e-10
        st.tol_gap_abs = 1e-10
        st.tol_gap_rel = 1e-10
        st.static_regularization_constant = 1e-11
        loss = np.ones(N)
        loss[:k] = 1.0
        loss[N - s.count :] = 5.0e-7
        solver = clarabel.DefaultSolver(
            sparse.diags(loss, format="csc"), obj * beta, mat, rhs, cones, st
        )
        result = solver.solve()
        X = X0 + np.array(result.x)
        if not 0.1 < obj @ X < 1.6:
            raise ValueError(result.status, obj @ X)
    return s, X, rec


def adjust(s, X, margin, *, initial=None):
    """Project the angular blocks back toward the feasible cone at fixed prices."""
    ind = s.d + 1 + s.mapping
    Y = X[ind]
    z = Y.copy()
    N = len(z)
    i, j, _u = packed(s.m)
    base = np.tile((i == j).astype(float), s.L + 1) * 1.5e-10
    keep = np.zeros((0, N + s.count))
    if initial is not None:
        keep = initial(s, X, z)
    prices = np.maximum(0, X[len(X) - s.count :])
    for it in range(25):
        A, a = refine(s, np.r_[z, prices], True, min(55, 40 + it * 2))
        B, b = refine(
            s, np.r_[z, prices], False, min(65, max(44, s.ind[-1] + 18) + it * 3)
        )
        print(
            it,
            round(time.monotonic() - s.t, 2),
            [f"{q:.3g}" for q in (max(a), max(b), np.linalg.norm(z - Y))],
            len(keep),
            flush=True,
        )
        if it > 0 and max(max(a), max(b)) < -0.2 * margin:
            break
        keep = np.vstack([keep, A[a > -0.5 * margin], B[b > -0.5 * margin]])
        H = sparse.vstack(
            [sparse.csr_matrix(keep[:, :N]), -sparse.eye(N)], format="csc"
        )
        rhs = np.r_[np.full(len(keep), -margin) - keep[:, N:] @ prices, -base] - H @ Y
        cones = [clarabel.NonnegativeConeT(len(keep))] + [
            clarabel.PSDTriangleConeT(s.m) for _ in range(s.L + 1)
        ]
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_iter = 140
        st.tol_feas = 1e-11
        st.tol_gap_abs = 1e-13
        st.tol_gap_rel = 1e-11
        st.static_regularization_constant = 1e-12
        result = clarabel.DefaultSolver(
            sparse.eye(N, format="csc"), np.zeros(N), H, rhs * 1000, cones, st
        ).solve()
        z = Y + np.array(result.x) / 1000
        for part in z.reshape(-1, len(i)):
            A0 = unpack(part, s.m)
            eig, vec = np.linalg.eigh(A0)
            if eig[0] < 1.0e-10:
                part[:] = pack((vec * np.maximum(eig, 1.0e-10)) @ vec.T)
    else:
        raise ValueError("geometry")
    X[ind] = z


def expand_even(blocks):
    zero = Matrix(blocks[0].nrows(), blocks[0].ncols())
    return [b for a in blocks for b in (a, zero)][:-1]


def snapshot(s, X, rec):
    """Freeze a rational kernel and look for a concrete old-sign violation."""
    n = s.n
    shape = s.shape
    m = s.m
    k = s.d + 1
    pol = s.proj.converter * arb_mat([[arb(x)] for x in s.proj.rotation @ X[:k]])
    coeff = [Q((x.mid() * 2**290).floor().unique_fmpz(), 2**290) for x in pol.entries()]
    U = rat(s.unit)
    B = rat(s.b)
    T0 = Matrix([[1, 0, 0], [-1, 2, 0], [1, -8, 8]])
    A = []
    for j, M in enumerate(blocks(s, X)):
        if j == 0:
            y = T0.transpose() * mat(M[1:, 0:1]) * (U / (2 * B))
        Gj = T0.transpose() * mat(M[-m:, -m:]) * T0 * rat(s.sc[j])
        assert Gj.det() > 0, (j, s.sc[j], np.linalg.eigvalsh(M), s.n)
        A.append(Gj)
    mass = U / (4 * B**2)
    C = (y.transpose() * A[0].inv() * y)[0, 0] / mass
    rec = dict(
        rec,
        s0=str(rat(s.s)),
        C=str(C),
        laguerre=list(map(str, coeff)),
        y=list(map(str, y.entries())),
        mass=str(mass),
        prices={},
        plane=dict(
            rec["plane"], A=[[[str(t) for t in row] for row in a.tolist()] for a in A]
        ),
    )
    if shape:
        rec["prices"] = [
            [u, w, i, j, h, str(rat(r)), str(rat(a))]
            for (i, j, h, r, u, w), a in zip(shape, X[s.w - s.count :] * s.scale)
            if a > 0
        ]
        seen = set()
        caps = []
        for (*_, u, w), cap in zip(shape, s.profile["caps"]):
            if (u, w) not in seen and any(
                (a, b) == (u, w) for a, b, *extra in rec["prices"]
            ):
                caps.append([u, w, *cap])
                seen.add((u, w))
        rec["profile"] = dict(s.profile, caps=caps)
        pts, val = refine(s, X[k + s.mapping], True, 50, points=True)
        j = val.argmax()
        if val[j] <= 0:
            rec.pop("profile")
            rec["prices"] = {}
        else:
            R = Q(rec["plane"]["radius"])
            rec["positive_triangle"] = [
                str(R - (R - 1) * Q(round(a * 10**10), 10**10))
                for a in np.cumprod(pts[j])
            ]
            print(
                "violation",
                float(
                    edge.positive_triangle(
                        n,
                        R,
                        rec["plane"]["powers"],
                        expand_even(A) if s.lattice else A,
                        rec["positive_triangle"],
                    )
                ),
                flush=True,
            )
    return rec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--start",
        type=Path,
        help="Use a complete certificate and only do the radial fit",
    )
    parser.add_argument("--degree", type=int)
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--beta", type=float, default=0.2)
    parser.add_argument("--iterations", type=int, default=22)
    parser.add_argument("--angle-margin", type=float)
    parser.add_argument("--repair-margin", type=float)
    parser.add_argument("--radial-margin", type=float, default=3.5e-8)
    args = parser.parse_args()
    n = args.n
    if not 46 <= n <= 93:
        parser.error("The seed range is 46 to 93.")
    from refit import fit_tools

    fit = fit_tools(args.sp2)
    if args.start:
        rec = json.loads(args.start.read_bytes())
        assert rec["dimension"] == n
    else:
        margin = args.angle_margin or (2.4e-8 if n < 73 else 9e-9 if n < 82 else 4e-9)
        s, X, rec = run(
            n, int(not args.control), args.beta, margin, args.iterations, fit
        )
        adjust(s, X, args.repair_margin or (1.5e-8 if n < 73 else 4e-9))
        rec = snapshot(s, X, rec)
    degree = args.degree or len(rec["laguerre"]) - 1
    rec = refit(fit, rec, float(old[n]["general_upper"]), degree, 0, args.radial_margin)
    value, cells = (
        edge.check(n, rec) if rec["prices"] else edge.harmonic.check(n, rec, False)
    )
    with args.out.open("x") as stream:
        stream.write(json.dumps(rec, separators=(",", ":")) + "\n")
    print("PASS", n, value.str(20), cells)


if __name__ == "__main__":
    main()
