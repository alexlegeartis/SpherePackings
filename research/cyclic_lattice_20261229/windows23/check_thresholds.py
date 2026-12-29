"""Verify strengthened 23-dimensional window thresholds after the rank-22 replay."""

import json
import sys
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_odd import atan, dual
from check_round import PI, prior
from polynomial import add, laguerre, positive

P_HIGH = Q(3141593, 10**6)
assert 16 * atan(5, 9) - 4 * atan(239, 4) < P_HIGH


def test(data):
    n, s, tol, beta, level, co, f, g, bad, near = [
        data[x] for x in ("n", "s", "tol", "beta", "level", "cos", "f", "g", "bad", "near")
    ]
    assert all(type(u) is int for u in (n, s, tol, beta, level, co, *f, *g, bad, near))
    assert n == 23 and s > 0 and bad > 0 and near > 0 and len(f) == len(g) > 0
    a, b = Q(tol, 1000), Q(beta, 1000)
    h, c = Q(level, 1000), Q(co, 10000)
    assert 0 < a <= b < Q(1, 8) and 0 < h <= prior(22) / 16
    delta = a + b / 2
    mode = data["mode"]
    extra = 0
    factor = 1
    if mode == "scale":
        den = (1 - delta) ** 2 - h * (2 + a)
        assert den > 0 and 4 * h * (4 + a) > 1
        extra = 2 * h // den
        width2 = 4 * h * (4 + a) * delta**2
    elif mode == "rank":
        assert h * (4 + a) < (1 - delta) ** 2
        width2 = delta**2
    else:
        assert mode == "span"
        factor = n + 1
        width2 = 0
    x2 = (2 * P_HIGH) ** 2 * width2
    assert x2 <= 2
    assert 0 < c <= sum((-x2) ** i / factorial(2 * i) for i in range(6))
    checks = dual(f, n, 0) + dual(g, n, 4 * PI**2 * h / s)

    def interval(t, L, R=None, cap=0):
        pol = laguerre([-x - t * y for x, y in zip(f, g)], n)
        if cap:
            pol = add(pol, [Q(cap, 2**i * factorial(i)) for i in range(101)])
        return positive(pol, L * s, None if R is None else R * s)

    for t in (1, c):
        checks += interval(t, 4, 4 + a)
    checks += interval(-1, 4, 4 + a, near)
    for t in (1, -1):
        checks += interval(t, 4 + a, 6 - b, bad)
        checks += interval(t, 6 - b, 6 + b)
        checks += interval(t, 6 + b, 8 - b, bad)
        checks += interval(t, 8 - b)
    q = sum((-1) ** i * x for i, x in enumerate(f))
    p = sum(f) + sum(g)
    assert p > 0 and q > 0
    target = (2 * PI / s) ** n * q**2 / 4

    def small(m):
        return (p + 2 * (m * bad + (factor * m + extra) * near)) ** 2 < target

    assert small(0)
    lo, hi = 0, 1
    while small(hi):
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if small(mid):
            lo = mid
        else:
            hi = mid
    return hi, extra, checks


def main():
    dataset = json.loads(Path(__file__).with_name("thresholds.json").read_text())
    out = {}
    print("Both tolerances in thousandths. Each count is a number of lines.")
    for data in dataset:
        a, b, mode = data["tol"], data["beta"], data["mode"]
        k, extra, checks = test(data)
        row = out.setdefault((a, b), {})
        assert mode not in row
        row[mode] = k
        print(
            f"  a={a:2} b={b:2} {mode:5} level={data['level']}/1000 extra={extra} k={k} checks={checks}"
        )
    verified = {}
    for pair, row in out.items():
        assert set(row) in ({"scale"}, {"rank", "span"})
        verified[pair] = min(row.values())
    assert verified == {
        (5, 5): 5715,
        (10, 10): 5337,
        (15, 15): 4853,
        (20, 20): 4243,
        (25, 25): 3478,
        (30, 30): 2525,
        (35, 35): 1352,
        (38, 38): 525,
        (40, 40): 384,
        (50, 50): 207,
        (5, 80): 1482,
        (20, 60): 1161,
    }
    print("PASS 12 strengthened window thresholds")


if __name__ == "__main__":
    main()
