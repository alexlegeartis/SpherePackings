"""Optional origin and Laguerre refit for a local witness. Only check.py certifies it."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import linprog

from check import Matrix, N, density, extract, verify


def basis(degree, s):
    a = np.empty((degree + 1, len(s)))
    a[0], a[1] = 1, 1 - s / 8
    for j in range(1, degree):
        a[j + 1] = ((2*j + 8 - s) * a[j] - j * a[j - 1]) / (j + 8)
    return a.T


def fit(doc, degree, guard):
    local = extract(doc)
    unit = doc["unit"]
    k, m = len(local["B"]), degree + 1
    t, f, e = (float(Fraction(local[key])) for key in ("T", "f", "e"))
    end = 4 + 2 * e

    def scaled(a):
        return np.array(a, dtype=float) / float(unit)

    c = scaled(doc["G"][0][0][1:])
    b, even, odd, cap, old = [scaled(local[x]) for x in ("B", "even", "odd", "C", "z")]
    eig, vec = np.linalg.eigh(b)
    root = vec * np.sqrt(eig * (2 * N))
    v = np.linalg.solve(root, c)
    step = 0.001
    # Variables are normalized z, tau, u and h. Before normalization the
    # center vector is root @ (v + step*u/tau). Each h_i bounds u_i^2/tau.
    sign = (-1.)**np.arange(m)
    obj = np.r_[np.ones(m), v@v, 2 * step * v, np.full(k, step**2)]
    norm = np.r_[sign, np.zeros(2*k + 1)]
    free = (None, None)
    bounded = (0, None)
    bounds = [free]*m + [bounded] + [free]*k + [bounded]*k

    def rows(i, r):
        a = basis(degree, 16*r)
        w = np.zeros((len(r), k + 1))
        if i == 0:
            a *= -sign
        if i == 1:
            x = (r - 1) / (t - 1)
            u = chebvander(2*x - 1, k - 1) * (1 - x[:, None])
            y = chebvander(2*x - 1, len(cap) - 1)
            d = np.sum((u@even + r[:, None]*(u@odd))*u, axis=1) / 2
            d += (1-x) * np.maximum(0, 1-f*x)**2 * np.sum((y@cap)*y, axis=1)
            d += local["diamond"] * 1e-15 * 540**2 * (1-x) * np.maximum(0, 1-((r-1)/.0045)**6)
            w[:, 0], w[:, 1:] = d, u@root
            w *= np.exp(8*r[:, None])/N
        if i == 2:
            w[:, 0] = -basis(len(old)-1, 16*r)@old
        scale = np.maximum(abs(a).max(axis=1), abs(w).max(axis=1))
        w[:, 0] += w[:, 1:]@v
        w[:, 1:] *= step
        return np.c_[a, w, np.zeros((len(r), k))] / scale[:, None]

    def grid(n):
        def ray(lo):
            lim = (4*degree + 100) / 16
            return np.r_[np.linspace(np.sqrt(lo), np.sqrt(lim), n*degree)**2,
                         np.geomspace(lim, 125, 50)[1:]]
        short = np.unique(np.r_[np.linspace(1, t, n*44), np.linspace(1, 1.0045, n*22),
                                 1+(t-1)/f])
        return ray(0), short, np.linspace(t, end, n*50), ray(end)

    cuts = np.tile(np.array([0, .01, -.01, .05, -.05, .2, -.2, 1, -1, 3, -3, 20, -20])[:, None],
                   (1, k))
    samples = [rows(i, r) for i, r in enumerate(grid(3))]
    dense = [(r, rows(i, r)) for i, r in enumerate(grid(42))]
    for iteration in range(30):
        # Tangents to the quadratic perspectives at the current knots.
        planes = np.zeros((cuts.size, len(obj)))
        eye = np.tile(np.eye(k), (len(cuts), 1))
        planes[:, m] = -cuts.ravel()**2
        planes[:, m+1:m+1+k] = 2*cuts.ravel()[:, None]*eye
        planes[:, -k:] = -eye
        mat = np.vstack(samples)*2500
        sol = linprog(obj, A_ub=np.vstack([mat, planes]),
                      b_ub=np.r_[np.full(len(mat), -guard*2500), np.zeros(len(planes))],
                      A_eq=norm[None, :], b_eq=[1.], bounds=bounds, method="highs-ds",
                      options={"primal_feasibility_tolerance": 1e-9,
                               "dual_feasibility_tolerance": 1e-10})
        if not sol.success:
            raise RuntimeError(sol.message)
        a = sol.x
        tau = a[m]
        u = a[m+1:m+1+k] / tau
        cuts = np.vstack([cuts, u])
        gap = (tau * (u@u) - sum(a[-k:])) * step**2
        violation = -np.inf
        for i, (r, matrix) in enumerate(dense):
            z = matrix@a
            peaks = np.flatnonzero((z[1:-1] >= z[2:]) & (z[1:-1] >= z[:-2])) + 1
            q = r[peaks].copy()
            delta = (r[peaks+1]-r[peaks-1])/2
            for _ in range(7):
                l, mid, right = (rows(i, np.r_[q-delta, q, q+delta])@a).reshape(3, -1)
                shift = .5*(l-right)/np.minimum(l+right-2*mid, -1e-60)
                q = np.clip(q+delta*np.clip(shift, -1, 1), r[0], r[-1])
                delta *= .11
            new = rows(i, np.unique(np.r_[q, r[peaks], r[0], r[-1]]))
            err = new@a
            violation = max(violation, max(err))
            samples[i] = np.vstack([samples[i], new[err > -.5*guard]])
        print(iteration, (sol.fun + gap) * 256 / 40320, violation, gap, flush=True)
        if violation < -.15*guard and gap < guard*8:
            break
    else:
        raise RuntimeError("no convergence")

    def integers(values):
        return [round(Fraction(float(x))*unit) for x in values]

    z, c = integers(a[:m]/tau), integers(root@(v+step*u))
    col = Matrix([c])
    cost = (col * Matrix(local["B"]).inv() * col.transpose())[0, 0]
    g = int(cost.floor()) + 1
    upper = "0.%016d" % (int(density(z, g) * 10**16) + 1)
    result = dict(z=z, c=c, g=g, upper=upper)
    verify(local, result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="local JSON claim")
    parser.add_argument("output", type=Path, help="new proposal")
    parser.add_argument("--degree", type=int, default=115)
    parser.add_argument("--guard", type=float, default=3.2e-12)
    args = parser.parse_args()
    proposal = fit(json.loads(args.input.read_bytes()), args.degree, args.guard)
    args.output.write_text(json.dumps(proposal, indent=2) + "\n")
