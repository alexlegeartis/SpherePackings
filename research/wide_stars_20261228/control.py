"""Dual lower bounds for radial refits of the earlier variable-pole inputs."""

import json
from bisect import bisect_right
from pathlib import Path

from flint import arb, arb_mat, ctx
from flint import fmpq as Q
from variable_poles_20261228 import verify as old

HERE = Path(__file__).resolve().parent
FLOORS = {
    17: "0.01751879",
    18: "0.01270232",
    22: "0.003544578",
    30: "0.000233418",
    31: "0.0001692602",
    32: "0.0001205074",
    33: "0.00008760438",
    34: "0.00006233933",
    35: "0.00004319865",
}
DIMS = tuple(FLOORS)
GAINS = {
    17: "4.150",
    18: "3.628",
    22: "2.966",
    30: "3.258",
    31: "4.694",
    32: "5.286",
    33: "7.282",
    34: "5.227",
    35: "2.121",
}


def dual(n, w, *, directory=HERE):
    """Solve for positive point weights with an exact Laguerre moment identity."""
    ctx.prec = 768
    d = len(w["laguerre"]) - 1
    assert d % 2 == 1 and n == w["n"]
    s, a = Q(w["s0"]), Q(n, 2)
    assert s > 0
    data = json.loads((directory / f"nodes{n}.json").read_bytes())
    columns = []
    rhs = [arb(-1)] * d
    final = arb(1)
    fixed, free = [], []
    for node, coeff in data:
        t = old.base.rational(float.fromhex(node))
        assert t < 0 or t >= s
        u = arb(abs(t))
        L = [arb(1), 1 - u / a]
        for j in range(1, d):
            L.append(((2 * j + a - u) * L[-1] - j * L[-2]) / (j + a))
        if t < 0:
            L = [-((-1) ** j) * v for j, v in enumerate(L)]
        if type(coeff) is int:
            # Unknown multiplier scaled by a dyadic to condition the system.
            weight = arb(Q(2) ** coeff)
            columns.append([weight * v for v in L])
            free.append((t, weight))
        else:
            weight = arb(old.base.rational(float.fromhex(coeff)))
            assert weight > 0
            fixed.append((t, weight))
            rhs = [v - weight * x for v, x in zip(rhs, L)]
            final += weight * L[d]
    assert len(free) == d - 1
    columns.append([arb(-((-1) ** j)) for j in range(d + 1)])
    x = (
        arb_mat([col[:d] for col in columns])
        .transpose()
        .solve(arb_mat([[v] for v in rhs]))
    )
    assert all(x[i, 0] > 0 for i in range(d))
    # The remaining coordinate is the multiplier of -z_d <= 0.
    final += sum(x[i, 0] * col[d] for i, col in enumerate(columns))
    assert final > 0
    points = fixed + [(t, v * x[i, 0]) for i, (t, v) in enumerate(free)]
    return x[d - 1, 0] * (arb(s) / 8) ** arb(a) / arb(a + 1).gamma(), [
        (t / s, y * (arb(t) / 2).exp()) for t, y in points if t > 0
    ]


def check(n, w, *, directory=HERE, price=Q(0)):
    """Charge the shared budget at a fixed nonnegative price, optionally zero."""
    assert price >= 0
    floor, points = dual(n, w, directory=directory)
    X, Y = [list(map(Q, w[k])) for k in ("knots", "phi")]
    B = sum(map(Q, w["gegenbauer"]))
    outer = Q(w["between"][0]), sum(map(Q, w["long"])) / B
    first = second = arb(0)
    for v, y in points:
        r = v - 1
        if r > X[-1]:
            continue
        i = min(len(X) - 1, bisect_right(X, r))
        phi = Y[i - 1] + (Y[i] - Y[i - 1]) * (r - X[i - 1]) / (X[i] - X[i - 1])
        g = (-arb(phi)).exp()
        a, b = outer if r > X[w["split"]] else (1, 1)
        first += y * a * g / B
        second += y * b * g * g / B
    assert first**2 + price < second
    for star in w["stars"]:
        assert "slope" not in star and "square" not in star
        h = old.gram_input(n, star)
        T = 1 / (2 - 2 * old.base.rational(float.fromhex(h["s0_hex"])))
        N, H, L, *_ = old.pole(h, star)
        first = second = arb(0)
        for v, y in points:
            if v >= T:
                continue
            q = v ** (-star["power"])
            r = 1 - q
            first += y * q
            second += y * q * (N - r * (H - r * L))
        # The full charge has an extra squared factor of at least one.
        assert Q(star["credit"]) >= 0
        assert first**2 < second + price * Q(star["credit"]) * B**2
    return floor
