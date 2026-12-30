"""Optional candidate generation. All results are checked separately."""

import argparse
import json
from functools import partial
from pathlib import Path

import highspy
import numpy as np
from flint import fmpq as Q

import replay
from certificate import ceiling, check, geometry, surcharge
from moments import bounds, edge

# isort: split
# moments loads the sibling proof packages before their optimizer code.
import search
from radial_fit import rational, refit
from refit import fit_tools


def profiles(n, p, R, shape):
    prof = search.channels(n, p, R, shape)
    oldcaps = [[u, w, *a] for (*_, u, w), a in zip(shape, prof["caps"])]
    prof["caps"] = list({(t[0], t[1]): t for t in oldcaps}.values())
    update = bounds(n, R, p, prof, 2)
    caps = {(u, w): (t, l) for u, w, t, l in update}
    prof["caps"] = [caps[u, w] for u, w, *_ in oldcaps]
    return prof


def hints(s, X, z):
    """Add cuts around cells that failed exact verification during discovery."""
    keep = np.zeros((0, len(z) + s.count))
    if not s.lattice and s.n == 87 and s.count:
        a = np.linspace(0, 1, 1001)
        H = s.rows3(np.stack([1 + 0 * a, a, 1 + 0 * a], axis=1), True)
        keep = np.vstack(
            [keep, H[H @ np.r_[z, np.maximum(0, X[len(X) - s.count :])] > -3e-7]]
        )
    if not s.lattice and s.n in (87, 88, 89):
        delta = np.linspace(-0.015, 0.015, 11)
        a, b, c = np.array(np.meshgrid(delta, delta, delta)).reshape(3, -1)
        if s.n in (87, 88):
            u, v, t = 0.882 + a, 0.03125 + b, 0.887 + c
            if s.n == 87:
                u, v, t = 0.05 + a, 0.75 + b, 0.875 + c
            x = s.R - (s.R - 1) * u
            y = s.R - (s.R - 1) * u * v
            hi = (x + y - s.R) / (2 * np.sqrt(x * y))
            pts = np.stack([u, v, (1 + hi * t) / (1 + hi)], axis=1)
        else:
            x = (1 + (s.R**0.5 - 1) * (0.455 + a)) ** 2
            y = (1 + (s.R**0.5 - 1) * (0.015 + b)) ** 2
            u, v = (s.R - y) / (s.R - 1), (s.R - x) / (s.R - y)
            hi = (x + y - s.R) / (2 * np.sqrt(x * y))
            pts = np.stack([u, v, (1 - 0.56 + c) / (1 + hi)], axis=1)
        H = s.rows3(pts, False)
        keep = np.vstack(
            [keep, H[H @ np.r_[z, np.maximum(0, X[len(X) - s.count :])] > -1e-7]]
        )
    if not s.lattice and s.n in (69, 81, 92):
        a = np.linspace(0, 1, 801)
        for pts in [
            np.stack([0 * a, 0 * a, (1 + 0.5 * a) / 1.5], axis=1),
            np.stack([a, 0 * a, 0 * a], axis=1),
        ]:
            H = s.rows3(pts, False)
            keep = np.vstack(
                [keep, H[H @ np.r_[z, np.maximum(0, X[len(X) - s.count :])] > -3e-7]]
            )
    return keep


def correct(
    z, proj, degree, m, rows, mesh, separate, *, n, goal, mag, tail, fine, targets
):
    """Solve in the correction to a feasible point, scaling the residual before pivoting."""
    z0 = z.copy()
    size = len(z)
    basis = np.r_[proj.normalization, np.zeros(m + 2)]
    obj = np.r_[proj.objective, np.zeros(m + 1), 1.0]
    h = highspy.Highs()
    for key, val in {
        "output_flag": False,
        "threads": 1,
        "solver": "simplex",
        "presolve": "off",
        "small_matrix_value": 1.0e-12,
        "primal_feasibility_tolerance": 1e-8,
        "dual_feasibility_tolerance": 1e-9,
    }.items():
        h.setOptionValue(key, val)
    h.addVars(size, np.full(size, -mag * 0.05), np.full(size, mag * 0.05))
    idx0 = np.arange(size, dtype=np.int32)
    h.changeColsCost(size, idx0, obj)
    h.addRow(mag * (1 - basis @ z0), mag * (1 - basis @ z0), size, idx0, basis)
    positions = [None]

    def add(pts, arr, level):
        num = len(arr)
        if num:
            h.addRows(
                num,
                np.full(num, -np.inf),
                mag * (level - arr @ z0),
                num * size,
                np.arange(0, num * size, size, dtype=np.int32),
                np.tile(idx0, num),
                arr.ravel(),
            )
            positions.extend(pts)

    def plane(t):
        add([None], np.r_[np.zeros(degree + 1), 2 * t, -(t @ t), -1.0][None, :], 0.0)

    def pad(t):
        return np.where(abs(t) > 3.25 * n, 1e-10, goal) if tail else goal

    add(mesh(2), rows(mesh(2)), -pad(mesh(2)))
    v = z[-2]
    w = z[degree + 1 : -2]
    for delta in np.r_[np.eye(m), -np.eye(m), np.zeros((1, m))]:
        plane(w / v + 0.001 * delta)

    for it in range(65):
        pts, extra = separate(z)
        score = extra @ z
        w, v = z[degree + 1 : -2], z[-2]
        if (
            it > 0
            and max(score) < -goal * 0.05
            and w @ w / v - z[-1] < (3e-13 if fine else 3e-11)
        ):
            break
        mask = score > -0.4 * goal if it else score > -4e-6
        add(pts[mask], extra[mask], -pad(pts[mask]))
        if w @ w / v - z[-1] > (5e-14 if fine else 5e-12):
            plane(w / v)
        h.run()
        if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            h.clearSolver()
            h.setOptionValue("dual_feasibility_tolerance", 1e-8)
            h.run()
            if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
                raise ValueError(h.getModelStatus())
        z = z0 + np.array(h.getSolution().col_value) / mag
    else:
        raise ArithmeticError("precision")

    targets.extend(
        t
        for t, w in zip(positions, h.getSolution().row_dual)
        if t is not None and w != 0.0
    )
    return z


def generate(args):
    n = args.n
    lattice = args.lattice
    scope = "lattice" if lattice else "general"
    fit = fit_tools(args.sp2)
    if args.mode in ("control", "trial"):
        mar = 1.5e-8 if n < 72 else 5.0e-9
        s, X, previous = search.run(
            n,
            int(args.mode == "trial"),
            0.15 if lattice else 0.42,
            mar,
            args.iterations,
            fit,
            lattice=lattice,
            profiles=profiles,
        )
        custom = args.hints
        if custom and n == 89 and args.mode == "trial" and args.repair_margin == 5.0e-8:
            # This repair continued from the first projected matrices.
            search.adjust(s, X, 2.0e-8, initial=hints)
        search.adjust(
            s,
            X,
            args.repair_margin or (2.0e-8 if custom else mar),
            initial=hints if custom else None,
        )
        raw = search.snapshot(s, X, previous)
        ref = float(search.old[n][scope + "_upper"])
        rec = refit(fit, raw, ref, 151, 0, args.radial_margin, lattice=lattice)
        stage = 2 if rec["prices"] else None
    else:
        if lattice:
            raise ValueError("Fixed comparisons are unrestricted.")
        rec, _ = replay.source(n)
        if rec["prices"]:
            stage = replay.STAGES.index(args.mode)
            if stage:
                p = rec["plane"]
                rec["profile"]["caps"] = bounds(
                    n, Q(p["radius"]), p["powers"][0], rec["profile"], stage
                )
        else:
            if args.mode != "harmonics":
                raise ValueError("No previous edge prices.")
            stage = None
    targets = []
    if args.epsilon or args.mode not in ("control", "trial"):
        ref = float(replay.OLD[n][scope + "_upper"])
        callback = partial(
            correct,
            n=n,
            goal=args.epsilon or (1.6e-11 if n < 75 else 8.0e-11),
            mag=args.scale,
            tail=args.tail,
            fine=args.fine,
            targets=targets,
        )
        rec = refit(
            fit,
            rec,
            ref,
            151,
            0,
            args.start_margin,
            lattice=lattice,
            polish=callback,
            bits=500 if args.fine else 290,
        )
    if stage in [0, 1]:
        geom, _ = geometry(n, rec, False)
        extra = surcharge(n, rec, geom, stage)
        x, cells = edge.radial(n, rec, *geom, extra)
        u = ceiling(x)
    else:
        u, cells = check(n, rec, lattice)
    print("PASS", scope, n, args.mode, u, cells)
    return {
        "scope": scope,
        "stage": stage,
        "upper": u,
        "certificate": rec,
        "proposed_nodes": [
            [
                int(t <= 0),
                str(max(Q(rec["s0"]), rational(abs(t))) if t > 0 else rational(abs(t))),
            ]
            for t in targets
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument(
        "mode", choices=["control", "trial", "harmonics", *replay.STAGES]
    )
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--lattice", action="store_true")
    parser.add_argument("--iterations", type=int, default=21)
    parser.add_argument("--repair-margin", type=float)
    parser.add_argument("--radial-margin", type=float, default=1.3e-8)
    parser.add_argument("--hints", action="store_true")
    parser.add_argument(
        "--epsilon", type=float, help="Enable the correction pass for trained matrices."
    )
    parser.add_argument("--start-margin", type=float, default=1.4e-8)
    parser.add_argument("--fine", action="store_true")
    parser.add_argument("--scale", type=float, default=1.0e6)
    parser.add_argument("--tail", action="store_true")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use an unused output path.")
    out = generate(args)
    with args.out.open("x") as stream:
        json.dump(out, stream)


if __name__ == "__main__":
    main()
