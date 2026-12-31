"""Radial tests, per-neighbor slope and division of pair charges among marks."""

from payment6 import Path, Q, c, near, middle, alpha, X
from core import json, M, phi, ends, radmax, z, A, loss
import counts

ccuts = [(2020, 2110, 0), (2110, 2140, 0), (2140, 2220, 1), (2220, 2250, 2)]


def checkmark(path):
    d = json.loads(Path(path).read_text())
    key = Path(path).stem
    p, n, m, i = (d["p"], d["n"], d["m"], d["i"])
    assert all(type(u) == int for u in [p, n, m, i] + d["v"]) and p > 0
    l, h = d["lo"], d["hi"]
    assert type(l) == type(h) == int
    assert (
        (l, h, i) in ccuts
        and key == f"m{p}_{n}_{ccuts.index((l, h, i))}"
        and m == p - 1
    )
    assert (n, p) in [(77, 1), (78, 1), (79, 1), (75, 2), (72, 3), (0, 4)]
    l, h = Q(l, 1000), Q(h, 1000)
    *v, s, r, t = map(lambda a: Q(a, 10**15), d["v"])
    assert len(v) % 16 == 0 and 1 < len(v) // 16 <= 15
    cols = [M([v[j : j + 16]]) for j in range(0, len(v), 16)]

    def f(j):
        a = [sum(k * b for k, b in zip(C.entries(), phi[j])) for C in cols]
        a[0] -= counts.D[j]
        return a

    ranges = [
        (Q(2), near, 0),
        (near, ends[1], 0),
        (ends[1], ends[2], 1),
        (ends[2], middle, 2),
        (middle, ends[3], 2),
        (ends[3], radmax, 3),
    ]

    def box(view, F, a, b, u, w):
        try:
            return counts.cellcheck(F, a, b, u, w)
        except Exception as e:
            raise AssertionError((view, str(e))) from e

    leaves = box("self", [sum(f(i)) - s], l, h, 0, 0)
    for k, (a, b, j) in enumerate(ranges):
        if 1 <= k <= 3 and not m:
            continue
        hi = alpha(b, h)
        F = f(j)
        if k == 0:
            F[0] -= r + Q(6, 1000) * (X - 2)
        elif k <= 3:
            F[0] -= t
        if k >= 4:
            leaves += box(k, F, a, b, -1, hi)
        else:
            extra = 2 if k == 0 and h <= c(211) else 0
            F[0] += Q(p * extra, 10**6)
            leaves += box((k, "low"), F, a, b, -1, c(31))
            F[0] += Q(p * ((45 if k else 90) - extra), 10**6)
            leaves += box((k, "high"), F, a, b, c(31), hi)
    cols[0] -= z
    cost = sum((u * B.inv() * u.transpose())[0, 0] for u, B in zip(cols, A))
    gain = 10**6 * (loss - cost / 2 + s + n * r + m * t)
    print(
        key,
        "gain",
        float(gain),
        "near",
        float(r * 10**6),
        "middle",
        float(t * 10**6),
        "leaves",
        leaves,
        flush=True,
    )
    return gain, r * 10**6, t * 10**6
