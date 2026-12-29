"""Numerical search for the 23D obstruction with the four short counts fixed."""

import itertools
import json
import math
import time
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import optimize
from scipy.optimize import linprog
from scipy.special import hyp0f1


def fit_classes(mode):
    N = 2**23 - 1
    ST = time.time()
    den = 32
    grain = 4
    tau = 7 / 8
    # Integer j = 32r. Restrictions on both long outputs up to 2+tau.
    r = np.array([32, 40, 48, 56]) / den
    k = len(r)
    tri = np.array(list(itertools.combinations_with_replacement(range(k), 3)))
    lng = []
    for i, j in itertools.combinations_with_replacement(range(k), 2):
        d = r[i] + r[j] - 2
        for a0 in np.unique(
            np.r_[2 + np.arange(int(d * den) + 1) / den, 2 + np.arange(19) * d / 18]
        ):
            b0 = 2 * (r[i] + r[j]) - a0
            if b0 >= 2 + tau or abs(a0 * grain - round(a0 * grain)) <= 1.0e-9:
                lng.append((i, j, a0))
    i, j, a = np.array(lng).T
    i = i.astype(int)
    j = j.astype(int)
    b = 2 * (r[i] + r[j]) - a
    t = np.concatenate([tri[:, u] for u in range(3)])
    u = np.concatenate([tri[:, (v + 1) % 3] for v in range(3)])
    v = np.concatenate([tri[:, (w + 2) % 3] for w in range(3)])
    bo = 2 * (r[t] + r[u]) - r[v]
    # Keep only long shells which can occur with another line in a class.
    short = np.arange(len(t))[bo < 2 + tau]
    pair = np.arange(len(i))[b < 2 + tau]
    bins = np.unique(np.r_[a[pair], b[pair], bo[short]])
    bins = np.rint(bins * 32).astype(int) / 32
    m = len(bins)
    base = 1.0e5 * r**8
    M0 = cp.Variable(k, nonneg=True)
    M = cp.multiply(M0, base)
    W = cp.Variable(len(i), nonneg=True)
    T = cp.Variable(len(tri), nonneg=True)
    tn = np.min(base[tri], axis=1) * np.median(base[tri], axis=1) / 20
    ln = base[i] * base[j]
    Tc = cp.multiply(T, tn)
    To = cp.hstack([Tc, Tc, Tc])
    Lc = cp.multiply(W, ln)
    fixed = np.array([47727.0, 18427.0, 3130467.0, 1490654.0])
    slack = 3.0e-6
    cons = [cp.sum(M) / N <= 0.999, M0 >= 0.0005]

    def gegen(x, p=16):
        Y = [np.ones(len(x)), x]
        for h in range(1, 2 * p):
            Y.append(((2 * h + 21) * x * Y[-1] - h * Y[-2]) / (h + 21))
        return np.array(Y[::2])

    J = np.r_[t, i]
    K = np.r_[u, j]
    ang = gegen(
        np.r_[
            (r[t] + r[u] - r[v]) / (2 * np.sqrt(r[t] * r[u])),
            (r[i] + r[j] - a) / (2 * np.sqrt(r[i] * r[j])),
        ]
    )
    Agg = np.eye(k * k)[k * J + K].T
    scales = base[J] * base[K]
    pairs = cp.hstack([To, Lc])
    for l, G in enumerate(ang):
        mat = cp.reshape((Agg * (G / scales)[None, :]) @ pairs, (k, k), order="C")
        mat = mat + mat.T + cp.diag(cp.multiply(1 / base, M0))
        if l == 0:
            cor = cp.reshape(M0, (k, 1), order="C")
            mat = cp.bmat([[np.ones((1, 1)), cor.T], [cor, mat]])
        if not l:
            cons += [M0 == fixed / base, mat[1:, 1:] == np.outer(fixed / base, fixed / base)]
            continue
        cons += [
            mat * (1 if l == 0 else min(2e6, 50 * 3**l))
            >> (slack if l else 0) * np.eye(mat.shape[0])
        ]
    V = math.pi**11.5 / math.gamma(12.5)
    Rx = 5.5
    B = np.r_[bins, np.arange(2 + tau, (Rx / 2) ** 2 + 0.0001, 1 / den)]
    WB = B**10.5 * (2.3e4)

    def om(rad, P, g=11.5):
        return hyp0f1(g, -np.square(np.pi * np.outer(P, rad)))

    tail = cp.Variable(len(B), nonneg=True)
    eta = cp.Variable()
    P = np.arange(0.0, 5, 0.009)
    rhs = np.c_[
        om(2 * np.sqrt(r), P) * (2 * base),
        sum(np.split(om(2 * np.sqrt(bo), P), 3, axis=1)) * (2 * tn),
        om(2 * np.sqrt(B), P) * WB,
        -om([Rx], P, 12.5) * V * Rx**23 / 2,
    ]
    w = 1 / np.maximum(np.abs(rhs).max(axis=1), 1)
    cons += [(rhs * w[:, None]) @ cp.hstack([M0, T, tail, eta]) >= -w + 1.0e-9]

    def index(x):
        return np.searchsorted(bins, np.rint(x * 32) / 32) + k

    # PSD on all individual lengths in each class.
    left = np.r_[v[short], index(a[pair])]
    right = np.r_[index(bo[short]), index(b[pair])]
    cos = np.r_[
        (r[t[short]] - r[u[short]]) / np.sqrt(bo[short] * r[v[short]]),
        (r[i[pair]] - r[j[pair]]) / np.sqrt(a[pair] * b[pair]),
    ]
    mass = cp.hstack([To[short], Lc[pair]])
    Diag = np.eye(m)[index(bo[short]) - k].T @ To[short]
    empty = cp.multiply(WB[:m] / 2, tail[:m])
    dd = cp.hstack([M, Diag + empty])
    s = k + m
    fac = np.sqrt(np.r_[base, WB[:m] * 0.2])
    G0 = np.eye(s * s)[s * left + right].T
    for l, h in enumerate(gegen(cos, 2)):
        mat = cp.reshape((G0 * (h / (fac[left] * fac[right]))[None, :]) @ mass, (s, s), order="C")
        mat = mat + mat.T
        if not l:
            # occupancy block, with diagonal of empty lines removed
            cons += [
                mat + cp.diag(cp.multiply(1 / fac**2, cp.hstack([M, Diag]))) >> slack * np.eye(s)
            ]
        mat += cp.diag(cp.multiply(1 / fac**2, dd))
        if not l:
            cor = cp.reshape(cp.multiply(1 / (fac * np.sqrt(N)), dd), (s, 1), order="C")
            mat = cp.bmat([[np.ones((1, 1)), cor.T], [cor, mat]])
        cons += [
            mat >> (0.00023 if not l and mode == "distribution" else slack) * np.eye(mat.shape[0])
        ]
    if mode != "limit":
        # Chords of the binomial coefficient at consecutive integers.
        assert (
            r[3] == 1.75 and tuple(tri[3]) == (0, 0, 3) and i[2] == 0 and j[2] == 1 and a[2] == 2.25
        )
        for degree in range(13, 28):
            cons += [(Lc[2] - degree * Tc[3] + degree * (degree + 1) / 2 * M[3]) / 1.0e8 >= 0.0001]
    target = {"limit": 1.024, "chord": 1.025, "distribution": 1.023}[mode]
    delta = cp.Variable(nonneg=True)
    cons += [eta >= target, W >= delta, T >= delta, tail[:m] >= delta]
    prob = cp.Problem(cp.Maximize(delta), cons)
    prob.solve(
        solver="CLARABEL",
        max_iter=240,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1.0e-7,
        static_regularization_constant=1e-9,
    )
    if M.value is None:
        raise ValueError(prob.status)
    print("Class fit", time.time() - ST, prob.status, eta.value, flush=True)
    return {
        "r": r,
        "i": i,
        "j": j,
        "a": a,
        "B": B,
        "WB": WB,
        "M": M.value,
        "T": Tc.value,
        "W": Lc.value,
        "tail": tail.value,
    }


def fit_radial(rec):
    r = rec["r"]
    tri = np.array(list(itertools.combinations_with_replacement(range(len(r)), 3)))
    t, u, v = [np.concatenate([tri[:, (i + j) % 3] for j in range(3)]) for i in range(3)]
    bo = 2 * (r[t] + r[u]) - r[v]

    # Use scaled rational weights for the formal data.
    def rational(x):
        return np.rint(x * 1.0e5) / 1.0e5

    M = rational(rec["M"])
    To = np.tile(rational(rec["T"]), 3)
    Rmax = 5.5
    den = 32
    low = rec["B"] < 2.875
    M = np.r_[M, rational(rec["WB"][low] * rec["tail"][low] / 2)]
    r = np.r_[r, rec["B"][low]]

    V = math.pi**11.5 / math.gamma(12.5)
    r0 = 2 * np.sqrt(bo)

    def om(rad, P, g=11.5):
        return hyp0f1(g, -np.square(np.pi * np.outer(P, rad)))

    def values(P):
        rhs = 1.0 + om(2 * np.sqrt(r), P) @ (2 * M) + om(r0, P) @ (2 * To)
        A = om(2 * np.sqrt(B), P)
        G = om([Rmax], P, 12.5)[:, 0]
        return rhs, np.c_[A * (WB[None, :]), -G[:, None] * V * Rmax**23 / 2]

    B = np.arange(2.875, (Rmax / 2) ** 2 + 0.5 / den, 1 / den)
    B = B[B <= (Rmax / 2) ** 2 + 1e-9]
    WB = (B / 1.0) ** 10.5 * (2.3e4)

    def evalx(q, x):
        good = x[:-1] > 0
        return (
            1.0
            + om(2 * np.sqrt(r), q) @ (2 * M)
            + om(r0, q) @ (2 * To)
            + om(2 * np.sqrt(B[good]), q) @ (WB[good] * x[:-1][good])
            - om([Rmax], q, 12.5)[:, 0] * (x[-1] * V * Rmax**23 / 2)
        )

    def fit(P):
        rhs, A = values(P)
        rn = 1 / np.maximum(np.abs(A).max(axis=1), 1)
        chirow = np.zeros(len(WB) + 1)
        x = linprog(
            -np.eye(1, len(WB) + 1, len(WB))[0],
            np.vstack([-A * rn[:, None], chirow]),
            np.r_[(rhs - 0.00035) * rn - 4.0e-9, 0.9999],
            bounds=(0, None),
            method="highs-ds",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1.0e-9,
                "dual_feasibility_tolerance": 1.0e-9,
            },
        )
        if x.x is None:
            raise ValueError(x.message)
        q = np.arange(0.0, max(7, 1.3 * Rmax), 0.002)
        g = evalx(q, x.x)

        def loc(i):
            return optimize.minimize_scalar(
                lambda t: evalx([t], x.x)[0],
                bounds=(q[i] - 0.002, q[i] + 0.002),
                method="bounded",
                options={"xatol": 1.0e-11},
            )

        ls = [
            loc(i)
            for i in np.where((g[1:-1] < g[:-2]) & (g[1:-1] < g[2:]) & (g[1:-1] < 0.2))[0] + 1
        ]
        print(Rmax, den, len(P), x.x[-1], len(x.x[x.x > 0]), min(h.fun for h in ls), flush=True)
        lo = [h.x for h in ls if h.fun < 0.95 * 0.00035]
        return lo, {"x": x.x, "B": B, "WB": WB, "A": V * Rmax**23 / 2}

    P = np.arange(0.0, max(Rmax * 1.1, 5), 1 / (Rmax * 18))
    for j in range(12):
        lo, result = fit(P)
        if not lo:
            break
        P = np.unique(np.r_[P, lo])

    return result


def integer_data(a, b):
    H = 10**9
    M = [round(float(x)) for x in a["M"]]
    T = [round(float(x)) for x in a["T"]]
    # Round the pair counts, then impose the exact totals within each type.
    W = [
        [int(i), int(j), str(Q(x).limit_denominator(1000)), round(float(w))]
        for i, j, x, w in zip(a["i"], a["j"], a["a"], a["W"])
    ]
    tail = [
        [round(float(y * 32)), round(float(z) / 2)]
        for y, z in zip(a["B"], a["WB"] * a["tail"])
        if y < 2.875 and z > 0
    ] + [
        [round(float(y * 32)), round(float(z) / 2)]
        for y, z in zip(b["B"], b["WB"] * b["x"][:-1])
        if z > 0
    ]
    vol = round(float(b["A"] * b["x"][-1]) * H)
    totals = {
        (i, j): (M[i] * (M[i] - 1) // 2 if i == j else M[i] * M[j])
        for i, j in combinations_with_replacement(range(len(M)), 2)
    }
    for tri, x in zip(combinations_with_replacement(range(len(M)), 3), T):
        for ij in itertools.combinations(tri, 2):
            totals[ij] -= x
    for i, j, y, x in W:
        totals[i, j] -= x
    for ij, x in totals.items():
        pos = max([p for p, row in enumerate(W) if row[:2] == list(ij)], key=lambda p: W[p][3])
        W[pos][3] += x
    return {"M": M, "T": T, "W": W, "tail": tail, "vol": vol}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode", nargs="?", choices=["limit", "chord", "distribution"], default="limit"
    )
    args = parser.parse_args()
    data = fit_classes(args.mode)
    result = integer_data(data, fit_radial(data))
    if args.mode == "chord":
        result["chord"] = True
    if args.mode == "distribution":
        from fit_distribution import fit_distribution

        result["distribution"] = fit_distribution(result)
    Path(f"proposed-{args.mode}.json").write_text(json.dumps(result, indent=2) + "\n")
