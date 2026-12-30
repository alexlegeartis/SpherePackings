"""Optional line-kernel search. Always replay the result before using it."""
import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.optimize import linprog

import compact
from compact_profiles_20261212 import search
from inputs import HERE, exterior


def solve(n, d, scale, cost, tolerance, shift=None):
    """Separate the sign constraint at the local maxima on the half interval."""
    x = np.linspace(0, .5, 301)
    y = np.linspace(0, .5, 3001)
    G = search.geg(n, d, y)[:, ::2]
    initial = shift is not None
    for i in range(32 if initial else 19):
        A = search.geg(n, d, x)[:, 2::2] * scale
        norm = 1/np.maximum(np.max(abs(A), axis=1), 1)
        res = linprog(cost, A_ub=A*norm[:, None], b_ub=-norm, method="highs" if initial else "highs-ds",
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        if not res.success:
            raise ValueError(res.message)
        c = np.r_[1., res.x*scale]
        h = G@c
        w = y[(h == maximum_filter1d(h, 3)) & (h > (-100 if initial else -5000))]
        for dx in (1e-4, 2e-5, 4e-6, 1e-6, 2e-7):
            H = search.geg(n, d, np.r_[w-dx, w, w+dx])[:, ::2]
            left, mid, right = (H@c).reshape(3, -1)
            change = (left-right)/np.minimum(left+right-2*mid, -1e-20)
            w = np.clip(w + .5*dx*np.clip(change, -2, 2), 0, .5)
        residual = max(search.geg(n, d, w)[:, ::2]@c)
        if residual < 1e-6 or (initial and i == 15 and residual < 1e-3):
            if shift is None:
                break
            full = np.zeros(d+1)
            full[::2] = c
            _, p, h = search.slope(n, full)
            cost = scale*(1/c.sum()+shift*p[2::2]/h)
            shift = None
        x = np.r_[x, w]
    c[0] -= max(tolerance, (1.25 if initial else 1.15)*residual)
    assert c[0] > 0
    full = np.zeros(d+1)
    full[::2] = c/c[0]
    return np.trim_zeros(full, "b")


def design(n, c, adjusted):
    size, guard = (52, .0005) if adjusted else (48, .0007)
    _, knots, phi = search.design(n, c, N=size, safety=guard)
    x, f = list(map(Fraction, knots)), list(map(Fraction, phi))
    for j in range(2, len(x)):
        slope = (f[j-1]-f[j-2])/(x[j-1]-x[j-2])
        f[j] = max(f[j], f[j-1]+slope*(x[j]-x[j-1]))
    return dict(gegenbauer=list(map(str, map(Fraction, c))),
                knots=list(map(str, x)), phi=list(map(str, f)))


def angular(n, initial, weight, eta):
    d = 2*(8+n//7)
    ref = initial.sum()/2 if n >= 49 else math.exp(.35*n+3)/2
    scale = np.maximum.accumulate(np.r_[initial, np.zeros(d)])[2:d+1:2]
    if n < 49:
        scale = np.minimum(scale, ref)
    scale = np.maximum(scale, ref*1e-10)
    c = solve(n, d, scale, scale/ref, 3e-6, weight)
    k = design(n, c, False)
    if not eta:
        return k
    # Linearize the log of the isosceles cap at a nearly active outer radius.
    r = .96*float(Fraction(k["knots"][-1]))
    d = len(c)+5
    scale = np.maximum.accumulate(np.r_[c, np.zeros(6)])[2::2]
    a, b = search.geg(n, d, np.array([(1-r)/2, np.sqrt(1+r)/2]))[:, ::2]
    cur = np.r_[c, np.zeros(6)][::2]
    gradient = b[1:]/(b@cur) - a[1:]/(a@cur)
    c = solve(n, d, scale, scale*(1/c.sum()+eta*gradient), 1.5e-6)
    return design(n, c, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--weight", type=float)
    args = parser.parse_args()
    n = args.n
    sp2 = args.sp2.resolve()
    rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=sp2, text=True)
    assert rev.strip() == exterior.SP2
    sys.path[:0] = [str(sp2/"sprint/a18"), str(sp2)]
    import fit
    import check
    check.high.RELEASE = HERE.parent/"two_shells_20261225"
    with (HERE/"line-parameters.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if int(r["n"]) == n)
    with (HERE/"baseline.csv").open() as f:
        old = {int(r["n"]): float(r["lattice_registered"]) for r in csv.DictReader(f)}
    eta = float(row["profile_weight"]) if args.weight is None else args.weight
    source = fit.source_data(52 if n == 51 else max(n, 49))
    seed = np.array(list(map(fit.ff, source["gegenbauer"])))
    k = angular(n, seed, float(row["initial_weight"]), eta)
    ordinary_cap = fit.profile_cap

    def profile(_, data):
        # The unrestricted 51D branch uses a different geometry. Here every
        # dimension uses the ordinary profile with a factor 1/2 for lines.
        x, f, _ = ordinary_cap(52, data)

        def cap(v):
            a, b = f(v)
            return a/2, b/2

        return x, cap, 1

    fit.profile_cap = profile
    fit.source_data = lambda _: dict(k, kernel_weight="1", origin=["0"]*3)
    fit.previous = lambda: old
    proposal, _ = fit.fit(n, int(row["degree"]), round(.8*n+5, 3), margin=float(row["margin"]))
    record = {key: proposal[key] for key in ("dimension", "s0", "C", "amplitude", "laguerre")}
    record["kernel"] = k
    value, counts = compact.check(n, record, True)
    with args.out.open("x") as f:
        f.write(json.dumps(record, indent=2)+"\n")
    print("PASS", n, value.str(21), counts)


if __name__ == "__main__":
    main()
