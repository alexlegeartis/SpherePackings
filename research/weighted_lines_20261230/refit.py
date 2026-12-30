"""Refit the radial function, mass and center for fixed harmonic matrices."""
import argparse
import csv
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq as Q, fmpq_mat as Matrix
import numpy as np
from scipy.ndimage import maximum_filter1d

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "natural_upper_20261230"


def fit_tools(sp2):
    """Use the Fekete projector and linear model of the specified sp2 revision."""
    folder = sp2.resolve() / "sprint/a18"
    for filename, digest in [
        ("fit.py", "6d7b6b07cd2b63aa93d3d4e995a9a22cbc924ee69ea5e054bbbca58068036328"),
        ("check.py", "07c37eb5f9c11a3c95733ed0ab6a444b6be5717d07e84259127d543d02355c10"),
    ]:
        assert sha256((folder / filename).read_bytes()).hexdigest() == digest
    sys.path.insert(0, str(folder))
    import fit
    assert Path(fit.__file__).resolve() == folder / "fit.py"
    return fit


def rational(x):
    return Q(str(Fraction(float(x))))


def refit(fit, record, reference, lattice, degree, scale, margin):
    """Propose new coefficients. The exact proof is independent of this optimization."""
    n = record["dimension"]
    s = scale or float(Q(record["s0"]))
    k = record["plane"]
    R = float(Q(k["radius"]))
    m = len(k["powers"])
    blocks = [Matrix([list(map(Q, row)) for row in b]) for b in k["A"]]
    seed = Matrix([[Q(t)] for t in record["y"]]) / Q(record["mass"])
    norm = (seed.transpose()*blocks[0].inv()*seed)[0, 0]

    def array(a):
        return np.array(a.tolist(), dtype=float) / float(norm)

    even = array(sum(blocks if lattice else blocks[::2], Matrix(m, m)))
    odd = array(sum([] if lattice else blocks[1::2], Matrix(m, m)))
    L = np.linalg.cholesky(array(blocks[0]))
    start = np.linalg.solve(L, array(seed)[:, 0])
    unit = reference*math.exp(math.lgamma(1+n/2)-n/2*math.log(s/8))
    ctx.prec = max(300, 2*degree)
    proj = fit.Projector(n, degree, s, unit)
    size = degree+1+m+2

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
            out[ids, :degree+1] = basis
            if side:
                continue
            mask = t < s*R
            v = t[mask]/s
            g = np.maximum(0, (R-v)/(R-1))[:, None] ** np.array(k["powers"])
            factor = (2 if lattice else 4)*unit*np.exp(t[mask]/2-logs[mask])
            out[ids[mask], degree+1:-2] = (g@L)*factor[:, None]
            out[ids[mask], -2] = (((g@even)+v[:, None]*(g@odd))*g).sum(axis=1)*factor
        return out/np.linalg.norm(out, axis=1)[:, None]

    # Replace the scalar amplitude by a vector w, a mass v and a cost c.
    # The tangent inequalities 2 t.w - v |t|^2 <= c bound |w|^2 / v.
    model = fit.Model(proj, margin)
    h = model.solver
    h.deleteRows(h.getNumRow()-2, np.arange(2, h.getNumRow(), dtype=np.int32))
    h.deleteCols(3, model.columns[-3:])
    model.columns = np.arange(size, dtype=np.int32)
    h.addVars(m+2, np.r_[np.full(m, -50.), .22, 0.], np.full(m+2, 50.))
    h.changeColCost(size-1, 1.)

    def tangent(t):
        h.addRow(-math.inf, 0., m+2, model.columns[degree+1:], np.r_[2*t, -(t@t), -1.])

    for delta in np.r_[np.eye(m), -np.eye(m), np.zeros((1, m))]:
        tangent(start+.03*delta)

    def mesh(r):
        def spread(x):
            return np.r_[np.interp(np.arange(r*degree+1)/r, np.arange(degree+1), x),
                         np.geomspace(x[-1], 1e6, r*3)]
        a, b = proj.nodes
        return np.unique(np.r_[-spread(b), 0., spread(a), np.linspace(s, s*R, r*48),
                               np.linspace(s, s*R, 2049 if r > 10 else 1)])

    samples = mesh(24)
    full = rows(samples)
    z = model.update(rows(mesh(4)))
    for _ in range(145):
        values = full@z
        idx = np.flatnonzero(values == maximum_filter1d(values, 3))
        idx = idx[(idx > 0) & (idx+1 < len(values))]
        idx = idx[samples[idx-1]*samples[idx+1] > 0]
        x = samples[idx]
        step = .55*(samples[idx+1]-samples[idx-1])
        for _ in range(6):
            a, b, c = (rows(np.r_[x-step, x, x+step])@z).reshape(3, -1)
            x += np.clip(.5*(a-c)/np.minimum(a+c-2*b, -1.e-30), -1, 1)*step
            x = np.where(x > 0, np.maximum(x, s), np.minimum(x, 0))
            step *= .13
        extra = rows(np.r_[x, samples[idx], samples[0], samples[-1], 0, s, s*R])
        score = extra@z
        w, v = z[degree+1:-2], z[-2]
        if w@w/v-z[-1] > 1e-7:
            tangent(w/v)
        elif max(score) < -margin*.2:
            break
        z = model.update(extra[score > -.5*margin])
    else:
        raise ArithmeticError("Separation did not converge.")

    pol = proj.converter*arb_mat([[arb(x)] for x in proj.rotation@z[:degree+1]])
    coefficients = [Q((x.mid()*2**290).floor().unique_fmpz(), 2**290) for x in pol.entries()]
    y = Matrix([[rational(x*unit)] for x in L@w])
    mass = rational(v*unit/float(norm))
    charge = (y.transpose()*blocks[0].inv()*y)[0, 0]/mass
    return dict(record, s0=str(rational(s)), C=str(charge), laguerre=list(map(str, coefficients)),
                y=list(map(str, y.entries())), mass=str(mass))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the proof.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=("general", "lattice"))
    parser.add_argument("n", type=int)
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("--degree", type=int, default=131)
    parser.add_argument("--scale", type=float)
    parser.add_argument("--margin", type=float, default=4e-8)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    source = HERE / args.scope / f"n{args.n}.json"
    if not source.exists():
        parser.error("Choose an existing harmonic certificate in this scope.")
    if args.degree < 3 or args.degree % 2 == 0:
        parser.error("Use an odd radial degree of at least three.")
    with (OLD / "bounds-1-96.csv").open() as stream:
        old = {int(r["n"]): r for r in csv.DictReader(stream)}
    reference = float(old[args.n][args.scope+"_upper"])
    lattice = args.scope == "lattice"
    record = refit(fit_tools(args.sp2), json.loads(source.read_bytes()), reference, lattice,
                   args.degree, args.scale, args.margin)

    sys.path[:0] = [str(HERE), str(OLD)]
    import harmonic
    value, counts = harmonic.check(args.n, record, lattice)
    with args.out.open("x") as stream:
        stream.write(json.dumps(record)+"\n")
    print("PASS", args.scope, args.n, value.str(20), counts, args.out)


if __name__ == "__main__":
    main()
