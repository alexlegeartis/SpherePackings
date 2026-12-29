"""Search for candidates for the 23D short-vector test. Acceptance requires check_windows.py."""

import json
import math
from math import pi
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from find_odd import lag, rows


def solve(n, s, k, delta, level, ce):
    sig = (-1.0) ** np.arange(k + 1)
    a = rows(n, k, 0) * sig
    b = rows(n, k, 4 * 3.14159**2 * level / s) * sig

    def w(x, y, count=201):
        return np.linspace(x * s, y * s, count)

    vx = w(4, 4 + delta)
    v = lag(n, k, vx)
    w6 = w(6 - delta, 6 + delta)
    t = lag(n, k, w6)
    g = rows(n, k, (8 - delta) * s)
    m = np.vstack(
        [
            np.c_[-a, 0 * a],
            np.c_[0 * b, -b],
            np.c_[v, v],
            np.c_[v, ce * v],
            np.c_[t, -t],
            np.c_[t, t],
            np.c_[g, -g],
            np.c_[g, g],
        ]
    )
    m /= np.max(abs(m), axis=1)[:, None]
    I = np.eye(2 * k + 2)
    m = np.vstack([m, -I[-1], I[-1] - I[k], np.r_[-sig, 0 * sig], -np.ones(2 * k + 2)])
    cap = 2**-13
    goal = (2 * pi / s) ** (n / 2) / 2
    obj = np.r_[np.ones(k + 1) - goal * sig, np.ones(k + 1), 0.0]
    u = np.r_[w(4 + delta, 6 - delta, 1001), w(6 + delta, 8 - delta, 1001)]
    U = lag(n, k, u) * np.exp(-u[:, None] / 2)
    B = v * np.exp(-vx[:, None] / 2)
    r = np.vstack(
        [
            np.c_[U, -U, -np.ones(len(U)) * cap],
            np.c_[U, U, -np.ones(len(U)) * cap],
            np.c_[B, -B, np.ones(len(B)) * cap],
        ]
    )
    rr = np.r_[-np.full(len(U) * 2, 1e-6), np.full(len(B), 1.0 - 1.0e-6)]
    M = np.c_[m, np.zeros((len(m), 1))]
    opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}
    rs = linprog(
        obj,
        np.vstack([M, r / cap]),
        np.r_[np.full(len(m), -1e-7), rr],
        bounds=[(-100.0, 100.0)] * (len(obj) - 1) + [(0.0, 1.0)],
        options=opts,
    )
    if not rs.success:
        raise ValueError(rs.message)
    x = rs.x
    print(s, k, delta, -rs.fun / 2 / cap, x[-1], max(abs(x)), flush=True)
    W = 10**14
    z = [round(W * t) for t in x[:-1]]
    ans = {
        "n": n,
        "s": s,
        "tol": round(1000 * delta),
        "level": round(1000 * level),
        "cos": round(10000 * ce),
        "f": z[: k + 1],
        "g": z[k + 1 :],
        "bad": math.ceil(W * cap * (x[-1] + 0.0001)),
        "near": math.ceil(W * cap * (1 - x[-1] + 0.0001)),
    }
    return ans


if __name__ == "__main__":
    records = []
    for delta in [0.005, 0.01, 0.015, 0.02]:
        ce = math.floor(10000 * (1 - (6 * 22 / 7 * delta) ** 2 / 2)) / 10000
        records.append(solve(23, 5, 41, delta, 0.172, ce))
    Path("candidate-windows23.json").write_text(json.dumps(records, indent=2) + "\n")
