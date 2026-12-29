"""Propose the 23D threshold records. Acceptance requires check_thresholds.py."""

import json
import math
from math import pi
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import sys
from functools import lru_cache

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from find_odd import lag, rows as make_rows
from check_thresholds import test

rows = lru_cache(maxsize=10)(make_rows)


def solve(n, s, k, delta, level, ce, beta, strict):
    cap_nodes = 301 if strict else 201
    slack = 4e-7 if strict else 1e-7
    sig = (-1.0) ** np.arange(k + 1)
    a = rows(n, k, 0) * sig
    b = rows(n, k, 4 * 3.14159**2 * level / s) * sig

    def w(x, y, count=61):
        return np.linspace(x * s, y * s, count)

    vx = w(4, 4 + delta)
    v = lag(n, k, vx)
    w6 = w(6 - beta, 6 + beta)
    t = lag(n, k, w6)
    g = rows(n, k, (8 - beta) * s)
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
    u = np.r_[w(4 + delta, 6 - beta, cap_nodes), w(6 + beta, 8 - beta, cap_nodes)]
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
        np.r_[np.full(len(m), -slack), rr],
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


def propose(a, b, h, mode):
    d = a / 1000 + b / 2000
    if mode == "scale":
        d *= 2 * math.sqrt(h / 1000 * (4 + a / 1000))
    if mode == "span":
        d = 0
    co = math.floor(10000 * math.cos(2 * pi * d) - 0.01) / 10000 if d else 1.0
    record = solve(23, 5, 41, a / 1000, h / 1000, co, b / 1000, (a, b) == (20, 20))
    record.update(beta=b, mode=mode)
    print("verified candidate", a, b, mode, test(record))
    return record


if __name__ == "__main__":
    tasks = [(a, a, 391, "scale") for a in (5, 10, 15, 20, 25, 30, 35, 38)]
    tasks.extend(
        [
            (40, 40, 218, "rank"),
            (40, 40, 391, "span"),
            (50, 50, 211, "rank"),
            (50, 50, 391, "span"),
            (5, 80, 391, "scale"),
            (20, 60, 391, "scale"),
        ]
    )
    records = [propose(*task) for task in tasks]
    Path("proposed-thresholds.json").write_text(json.dumps(records, indent=2) + "\n")
