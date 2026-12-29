"""Optional replay of the last sampled SDP. Floating point is only for discovery."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
import math
import os
from pathlib import Path
import sys

import cvxopt as cv
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Polynomial
import numpy as np
from numpy.polynomial import chebyshev as cheb

from check import CLAIM, HERE, N, density, flat, require

sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212.search import geg, lag
from weighted_stars_20261225.moments import radial_diagonal

# Parameterization and conditioning of the sampled problem.
T = 1.605
SPAN = T - 1
EPS = .04
NECK = .016
K = 10
BLOCKS = 17
ELL = 6
DEGREE = 83
F = 16695 * .0001
SCALE = np.array([.005, .03, .16, .35, 1.3, 1.5, 2., 2.] + [3.] * 9)


def module(src, digest):
    require(sha256(src.read_bytes()).hexdigest() == digest, f"source mismatch for {src}")
    spec = importlib.util.spec_from_file_location(src.stem, src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def projection(data):
    """Factor M_0 in evaluation coordinates at Chebyshev points on the cap."""
    b, diag, block, basis = radial_diagonal(data)
    c = float.fromhex(data["s0_hex"])
    d = data["d_bv"]

    def rational(x):
        return Q(*float(x).as_integer_ratio())

    def array(a):
        return np.array([[int(v.p)/int(v.q) for v in row] for row in a.tolist()])

    # Exact power-to-Chebyshev conversion before rounding to double.
    p = diag(Polynomial([rational((c-1)/2), rational((c+1)/2)]))
    dc = []
    for i in range(p.degree()+1):
        alpha = sum(p[j]*Q(math.comb(j, (j-i)//2), 2**(j-(i>0)))
                    for j in range(i, p.degree()+1, 2))
        dc.append(int(alpha.p)/int(alpha.q))

    grid = np.cos(np.pi*np.arange(d+1)/d)
    a = Matrix([[p(rational((c-1)/2 + (c+1)*v/2)) for p in basis] for v in grid])
    lam, v = np.linalg.eigh(array(a * Matrix(block) * a.transpose()))
    keep = lam > 1e-10
    root = v[:, keep]*np.sqrt(lam[keep])
    back = (v[:, keep]/np.sqrt(lam[keep])).T @ array(a)
    u = np.zeros((len(back)+1, len(basis)+1))
    u[:-1, :-1] = back
    r = math.sqrt(int(b.p)/int(b.q))
    u[-1, -1] = 1/r
    coeff = cheb.chebfit(grid, np.c_[root, np.full(d+1, r)], d)
    return c, np.array(dc), coeff, u


def features(x, n):
    return cheb.chebvander(2*x-1, n-1)


def symmetric_terms(a, b):
    i, j = np.tril_indices(a.shape[1])
    v = .5*(a[:, :, None]*b[:, None, :] + b[:, :, None]*a[:, None, :])
    return np.where(i == j, 1., 2.) * v[:, i, j]


def unpack(v, n):
    i, j = np.tril_indices(n)
    out = np.zeros((n, n, *v.shape[1:]))
    out[i, j] = out[j, i] = v
    return out


class Problem:
    def __init__(self, cap, overlap):
        self.cap, self.overlap = cap, overlap
        self.cut, self.diag, self.root, self.back = projection(cap)
        self.rank = self.root.shape[1]
        sizes = [DEGREE+1, 1, K, K*(K+1)//2*BLOCKS, 1, ELL*self.rank, ELL*(ELL+1)//2, 1]
        pos = np.cumsum([0, *sizes])
        self.n = pos[-1]
        self.z, self.g, self.c, self.G, self.rho, self.W, self.C, self.gamma = (
            slice(i, j) for i, j in zip(pos, pos[1:]))
        self.signs = (-1.)**np.arange(DEGREE+1)

    def cones(self):
        eye = np.eye(self.n)
        blocks = []
        for j, v in enumerate(eye[self.G].reshape(BLOCKS, -1, self.n)):
            mat = unpack(v, K)
            if j == 0:
                pole = np.zeros((K+1, K+1, self.n))
                pole[0, 0] = eye[self.g][0]
                pole[1:, 0] = pole[0, 1:] = eye[self.c]
                pole[1:, 1:] = mat
                mat = pole
            blocks.append(mat)
        # Schur complement for the projected correction in factored coordinates.
        n = ELL+self.rank
        p = np.zeros((n, n, self.n))
        p[:ELL, :ELL] = unpack(eye[self.C], ELL)
        idx = np.arange(ELL, n)
        p[idx, idx] = eye[self.rho]
        p[:ELL, ELL:] = eye[self.W].reshape(ELL, self.rank, -1)
        p[ELL:, :ELL] = p[:ELL, ELL:].transpose(1, 0, 2)
        blocks.append(p)
        dims = [len(v) for v in blocks]
        lhs = -np.vstack([v.reshape(-1, self.n) for v in blocks])
        rhs = -4.5e-9 * np.concatenate([np.eye(d).ravel() for d in dims])
        return dims, lhs, rhs

    @staticmethod
    def taper(x):
        return np.maximum(0, 1-F*x)**2

    @staticmethod
    def radial(r):
        return lag(16, DEGREE, 16*r) * np.exp(-8*r[:, None])*N

    def diagonal(self, x):
        a = np.zeros((len(x), self.n))
        r = 1+SPAN*x
        v = (1-x[:, None])*features(x, K)
        h = np.tile(SCALE, (len(x), 1))
        h[:, 1::2] *= r[:, None]
        a[:, self.G] = .5*(h[:, :, None]*symmetric_terms(v, v)[:, None, :]).reshape(len(x), -1)
        a[:, self.c] = v*100*math.sqrt(SCALE[0])
        a[:, self.z] = self.radial(r)
        u = features(x, ELL)
        a[:, self.C] = .001*3600*((1-x)*self.taper(x))[:, None]*symmetric_terms(u, u)
        a[:, self.gamma] = 1e-6*self.overlap.row(SPAN, x)[:, None]
        return a/np.sqrt(abs(a[:, self.z]).max(axis=1).clip(min=1))[:, None]

    def rays(self, x):
        v = lag(16, DEGREE, abs(x))
        v[x <= 0] *= -self.signs
        a = np.zeros((len(x), self.n))
        a[:, self.z] = v/abs(v).max(axis=1, keepdims=True)
        return a

    def pair(self, x, y, d):
        a = np.zeros((len(x), self.n))
        r, s = 1+SPAN*x, 1+SPAN*y
        u = np.sqrt(r*s)
        t = (r+s-d)/(2*u)
        h = geg(16, BLOCKS-1, t)*SCALE
        h[:, 1::2] *= u[:, None]
        p = symmetric_terms(features(x, K), features(y, K))
        a[:, self.G] = (h[:, :, None]*p[:, None, :]).reshape(len(x), -1)
        angles = cheb.chebvander((2*t+1-self.cut)/(1+self.cut), len(self.diag)-1)
        v = angles[:, :len(self.root)]@self.root
        l, m = self.taper(x), self.taper(y)
        w = .001*(l*m)
        a[:, self.rho] = (w*(l*(1-x)+m*(1-y))*(angles@self.diag))[:, None]
        cross = (features(x, ELL)+features(y, ELL))[:, :, None]*v[:, None, :]
        a[:, self.W] = 120*w[:, None]*cross.reshape(len(x), -1)
        a[:, self.gamma] = 1e-6*self.overlap.add(SPAN, x, y, d)[:, None]
        return a

    def short(self, points):
        x, y, z = points.T
        a, b, c = 1-x, 1-x*y, 1-x*y*z
        return (self.pair(a, b, 1+SPAN*c) + z[:, None]*self.pair(a, c, 1+SPAN*b)
                + (y*z)[:, None]*self.pair(b, c, 1+SPAN*a))

    def long(self, points):
        x, y, z = points.T
        r, s = 1+SPAN*x, 1+SPAN*y
        hi = r+s+2*np.sqrt(r*s)
        d = hi+z*(T-hi)
        a = self.pair(x, y, d)
        u = d/2-1
        v = np.maximum(u, np.minimum(1/30, 6*(u+.0252)))
        slope = 23.3 if NECK <= .016 else 21.8
        for j in (30, 26, 22, 18, 16):
            v = np.maximum(v, np.minimum(1/16, (2*j-30.+slope*u/NECK)/j**2))
        for j in range(1, 16):
            p = 1/(j+1)
            v = np.maximum(v, np.minimum(1/j, p+p/EPS*(u-p)))
        for b in [.33, .4, .5, .6, .75, 1, 1.25, 1.5]:
            v = np.maximum(v, (2*b/15+u*((1-2*b)/15+b*b))/(1+b)**2)
        width = NECK+(EPS-NECK)*np.clip((abs(u)-.026)/.024, 0., 1.)
        credit = np.clip(v, 0, 1)*np.maximum(0., 1-(r+s-2)/width)
        a[:, self.z] += 2*credit[:, None]*self.radial(d)
        return a

    def solve(self, grid, solver):
        sizes, cones, guards = self.cones()
        linear = self.diagonal(grid["Y"]), self.rays(grid["X"])
        short, long = 100*self.short(grid["x0"]), 100*self.long(grid["x1"])
        guard = .008*np.maximum(0, 1-grid["x1"][:, 2]*2.7)**5
        a = np.vstack([*linear, short, long, -np.eye(self.n)[self.gamma], cones])
        b = np.r_[np.full(len(linear[0]), -8e-7), np.full(len(linear[1]), -5e-8),
                  np.full(len(short), -100*1.9e-7), -100*1.9e-7-guard, 0., guards]
        dims = dict(l=len(a)-len(cones), s=sizes, q=[])
        obj = np.zeros(self.n)
        obj[self.z] = 1
        obj[self.g] = 100**2/(2*N)
        eq = np.zeros((1, self.n))
        eq[0, self.z] = self.signs
        cv.solvers.options.update(show_progress=False, maxiters=75, abstol=4e-8,
                                  reltol=5e-8, feastol=.01, refinement=1)
        f, a, b, eq, norm = map(cv.matrix, [obj, a, b, eq, np.ones(1)])
        result = cv.solvers.conelp(f, a, b, dims, eq, norm,
                                   kktsolver=solver.setup(f, a, b, dims, eq, norm))
        require(result["status"] == "optimal", "sampled solver did not converge")
        return self.round(np.ravel(result["x"]))

    def round(self, s):
        unit = 10**22

        def integer(v):
            if np.ndim(v):
                return [integer(x) for x in v]
            return round(Fraction(float(v))*unit)

        z = integer(s[self.z])
        blocks = [integer(unpack(row, K)*SCALE[j])
                  for j, row in enumerate(s[self.G].reshape(BLOCKS, -1))]
        g = integer(s[self.g][0]*100**2)
        c = integer(s[self.c]*100*math.sqrt(SCALE[0]))
        blocks[0] = [[g, *c]] + [[v, *row] for v, row in zip(c, blocks[0])]
        cap = dict(cap=self.cap, rho=integer(.001*s[self.rho][0]), m=2, f="3339/2000",
                   C=integer(3600*.001*unpack(s[self.C], ELL)),
                   W=integer((60*.001*s[self.W].reshape(ELL, self.rank))@self.back))
        gamma = round(Fraction(float(1e-6*s[self.gamma][0]))*10**15)
        upper = "0.%017d" % (int(density(z, g)*10**17)+1)
        return dict(G=blocks, T="321/200", caps=[cap], claim=upper, diamond=gamma, e="1/25",
                    h=1, neck=round(NECK * 10**6), shares="flat", sigma="16", unit=unit, z=z)


def repeat(sp2, output, *, package=HERE, digest=CLAIM):
    cap = flat(sp2)["caps"][0]["cap"]
    os.environ.update(C0="540", POWER="6")
    solver = module(sp2 / "followup/solo16/universal/search/blkcvx.py",
                    "99c3a09dee485f872e0f206a098334daffe4712a8135832ebab70175917a3e28")
    overlap = module(sp2 / "followup/general16/diamond/expr.py",
                     "69e0f0f6eddb5d6fc5060ae1e0b3ca1946c8f9def3369038f6ef9f2fff47a9c7")
    with np.load(package / "samples.npz", allow_pickle=False) as grid:
        doc = Problem(cap, overlap).solve(grid, solver)
    raw = (json.dumps(doc, sort_keys=True, separators=(",", ":"))+"\n").encode()
    output.write_bytes(raw)
    print("Sampled ceiling", doc["claim"], "matches released input", sha256(raw).hexdigest() == digest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    repeat(args.sp2, args.output)
