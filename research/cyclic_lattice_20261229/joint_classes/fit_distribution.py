"""Construct an integer distribution matching single and pair counts of lengths.

Solve a linear program with a reserve of small configurations. First and second
finite differences of the columns allow integer repairs after rounding.
"""

import itertools
from collections import Counter
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog


def columns():
    for h in range(5):
        for a in range((23 if h == 4 else 0) + 1):
            for b in range((29 if h == 3 else (30 if h == 4 and not a else 0)) + 1):
                for c in range(361) if h in [2, 4] and not b else [0]:
                    for d in range(481) if (h in [1, 3, 4] and not a and not c) else [0]:
                        yield h, a, b, c, d


def build(u):
    h, a, b, c, d = u.T
    return np.array(
        [
            *(h == i for i in range(5)),
            (h == 1) * d,
            (h == 2) * c,
            (h == 3) * b,
            (h == 3) * d,
            (h == 4) * a,
            (h == 4) * b,
            (h == 4) * c,
            (h == 4) * d,
            *(x * (x - 1) // 2 for x in (a, b, c, d)),
            a * c,
            b * d,
        ],
        dtype=np.int64,
    )


def fit_distribution(d):
    M = np.array(d["M"])
    N = 8388607
    H = N - M.sum()
    W = np.zeros((4, 4), dtype=np.int64)
    A = np.zeros_like(W)
    for (i, j, k), w in zip(itertools.combinations_with_replacement(range(4), 3), d["T"]):
        for _ in range(3):
            b = 8 + 2 * (i + j) - k
            if b < 8:
                A[k, b - 4] += w
            i, j, k = j, k, i
    for i, j, x, w in d["W"]:
        a = Q(x) * 4
        b = 16 + 2 * (i + j) - a
        if b < Q(23, 2):
            assert a.denominator == b.denominator == 1
            W[int(a) - 8, int(b) - 8] += w
            W[int(b) - 8, int(a) - 8] += w
    B = np.array([v for j, v in d["tail"] if j < 92])
    rhs = np.r_[M, H, A[1, 3], A[2, 2], A[3, 1], A[3, 3], B, W.diagonal() // 2, W[0, 2], W[1, 3]]
    prof = np.asarray(list(columns()))
    co = build(prof)

    # Prepare small moment corrections on integer tuples
    def solve(seed, reserve):
        basis = [[] for _ in rhs]

        def add(ind, center, *directions):
            C = Counter()
            for vec in itertools.product((0, 1), repeat=len(directions)):
                p = tuple(
                    np.array(center) + sum(np.asarray(g) * f for g, f in zip(directions, vec))
                )
                C[p] += (-1) ** (len(vec) - sum(vec))
            y = build(np.array(list(C))) @ np.array(list(C.values()))
            if y[ind] < 0:
                y = -y
                C = Counter({x: -v for x, v in C.items()})
            assert y[ind] and not any(y[:ind])
            basis[ind].append((y[ind], C, y))

        cents = [
            (0, 0, 0, 0, 0),
            (1, 0, 0, 0, 103),
            (2, 0, 0, 173, 0),
            (3, 0, 20, 0, 197),
            (4, 17, 0, 2, 0),
        ]
        for i, c in enumerate(cents):
            add(i, c)

        def step(i, h):
            return np.eye(5, dtype=int)[i] * h

        for k, (g, q) in enumerate(
            [(1, 4), (2, 3), (3, 2), (3, 4), (4, 1), (4, 2), (4, 3), (4, 4)]
        ):
            c = (
                cents[g]
                if g < 4 or q == 1
                else {2: (4, 0, 14, 0, 0), 3: (4, 0, 0, 250, 0), 4: (4, 0, 0, 0, 20)}[q]
            )
            for h in [1] if q <= 2 else [1, 4, 16, 64]:
                add(5 + k, c, step(q, h))
        for i, q, c, vals in [
            (13, 1, cents[4], [1]),
            (14, 2, cents[3], [1]),
            (15, 3, cents[2], [1, 2, 4, 8, 16, 32]),
            (16, 4, cents[3], [1, 2, 4, 8, 16, 32, 64, 128]),
        ]:
            for h in vals:
                add(i, c, step(q, h), step(q, -h))
        for h in (1, 4, 16, 32):
            add(17, (4, 17, 0, 0, 0), step(1, -1), step(3, h))
        for h in (1, 4, 16, 64, 128):
            add(18, cents[3], step(2, 1), step(4, h))
        out = Counter()
        for ii, ops in enumerate(basis):
            for h, C, y in ops:
                for c, t in C.items():
                    out[c] += abs(t) * max(
                        reserve,
                        {9: 45, 10: 21, 13: 120, 14: 140, 15: 55, 16: 30, 17: 100, 18: 80}.get(
                            ii, reserve
                        ),
                    )
        target = rhs - build(np.array(list(out))) @ np.array(list(out.values()))
        sc = co.max(axis=1)
        r = linprog(
            np.random.default_rng(seed).random(len(prof)),
            A_eq=co / sc[:, None],
            b_eq=target / sc,
            method="highs-ds",
            options={"threads": 1},
        )
        if r.x is None:
            return
        found = np.flatnonzero(r.x > 1.0e-7)
        for p, x in zip(prof[found], r.x[found]):
            out[tuple(p)] += round(x)
        err = rhs - build(np.array(list(out))) @ np.array(list(out.values()))
        for i in [*range(13), 17, 18, 13, 14, 15, 16]:
            for h, C, y in reversed(basis[i]):
                m = round(err[i] / h)
                for c, t in C.items():
                    out[c] += m * t
                err -= y * m
        assert not any(err)
        return out

    for reserve in (4,):
        for seed in range(1, 22):
            out = solve(seed, reserve)
            if out is None:
                break

            if min(out.values()) >= 0:
                assert np.all(build(np.array(list(out))) @ np.array(list(out.values())) == rhs)
                return [list(map(int, k)) + [int(v)] for k, v in sorted(out.items()) if v]
    raise ValueError("No integer distribution found")
