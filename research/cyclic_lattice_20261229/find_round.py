"""Generate proposed character and width certificates. See check_round.py."""

import json
import sys
from math import ceil
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from check_round import prior
from find_odd import DELTA, lag, rows

LEVEL = {13: 83, 14: 74, 15: 90, 17: 90, 18: 90, 19: 88, 20: 90, 21: 90, 22: 90, 23: 90}


def fit(n, k, s, kind):
    signs = (-1.0) ** np.arange(k + 1)
    goal = (2 * np.pi / s) ** (n / 2) / np.sqrt(DELTA[n])
    cap = 2.0 / 2**n
    t = np.linspace(4 * s, 10 * s, 501)
    if kind == "round":
        eps = 1e-7
        level = LEVEL[n]
        lo = level * 4 * 3.14159**2 / (1000 * s)
        a = rows(n, k, 0) * signs
        b = rows(n, k, lo) * signs
        v = rows(n, k, 4 * s)
        w = rows(n, k, 10 * s)
        M = np.vstack(
            [np.c_[-a, 0 * a], np.c_[0 * b, -b], np.c_[v, v], np.c_[v, 0.968 * v], np.c_[w, -w]]
        )
        M /= np.max(abs(M), axis=1)[:, None]
        I = np.eye(2 * k + 2)
        M = np.vstack([M, -I[-1], I[-1] - I[k], np.r_[-signs, 0 * signs], -np.ones(2 * k + 2)])
        obj = np.r_[np.ones(k + 1) - goal * signs, np.ones(k + 1)]
        u = lag(n, k, t) * np.exp(-t[:, None] / 2)
        A = np.c_[u, -u]
    else:
        eps = 1e-6
        level = 16
        lo = 4 * 3.14159**2 * float(prior(n - 1)) / DELTA[n] / s
        # Multiplication by t in the normalized Laguerre basis in n+4 dimensions.
        T = np.zeros((k + 1, k))
        for j in range(k):
            T[j, j] = 2 * j + 2 + n / 2
            if j:
                T[j - 1, j] = -j
            T[j + 1, j] = -(j + 2 + n / 2)

        def basis(t, u):
            f = rows(n, k, t)
            g = rows(n + 4, k, t)
            return np.c_[f, g @ T * ((1.0 if u < 0 else 0.0) - 1 / n) + max(0, u) * g[:, :-1]]

        signs2 = np.r_[signs, -signs[:-1]]
        M = np.vstack(
            [
                basis(4 * s, 0),
                basis(4 * s, 0.16 * s),
                basis(10 * s, -1),
                -basis(lo, 0) * signs2,
                -basis(lo, -1) * signs2,
            ]
        )
        M /= np.max(abs(M), axis=1)[:, None]
        A = np.c_[lag(n, k, t), lag(n + 4, k - 1, t) * ((1 - 1 / n) * t[:, None])] * np.exp(
            -t[:, None] / 2
        )
        obj = np.r_[np.ones(k + 1) - goal * signs, np.zeros(k)]
        M = np.vstack([M, np.r_[-signs, np.zeros(k)], -np.eye(2 * k + 1)[k]])
    res = linprog(
        obj,
        np.vstack([M, A / cap]),
        np.r_[np.full(len(M), -eps), np.ones(len(A))],
        bounds=[(-100.0, 100.0)] * M.shape[1],
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if not res.success:
        raise ValueError(res.message)
    z = [round(x * 1e14) for x in res.x]
    out = {
        "n": n,
        "s": s,
        "f": z[: k + 1],
        "g": z[k + 1 :],
        "cap": ceil(cap * 1e14 * 1.005),
        "level": level,
    }
    print(kind, n, k, s, int(-res.fun / 2 / cap), flush=True)
    Path(f"candidate-{kind}{n}.json").write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    for n in map(int, sys.argv[1:] or LEVEL):
        fit(n, 35, 4 if n <= 17 else 5 if n <= 21 else 6, "round")
        fit(n, 25, 4 if n <= 17 else 5, "width")
