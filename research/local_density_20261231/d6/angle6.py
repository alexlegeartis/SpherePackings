"""Verify signed D6 matrices in the original Chebyshev coordinates."""

from payment6 import si, c, Q, Path, payments
from core import read_matrix, check_pd, G
import json


def compose(path, borrow):
    row = json.loads(Path(path).read_text())
    scale = row["scale"]
    assert scale == 10**11 and row["borrow"] == borrow and borrow in (0, 1, 2)
    T, layers = si.layers()
    blocks = [read_matrix(m) / scale for m in row["F"]]
    assert len(blocks) == 13
    for i, m in enumerate(blocks):
        assert m.nrows() == m.ncols() == 13 - i and m == m.transpose()
        corrected = m
        for layer in layers[1 : borrow + 1]:
            if i < len(layer):
                corrected = corrected + layer[i]
        check_pd(corrected, 13 - i)
    W = si.symmetric_power([blocks], T)
    g = [Q(t, scale) for t in row["g"]]
    assert len(g) == 14 and min(g) >= 0
    r = Q(row["r"], scale)
    a = si.repeated(W)
    h = a(1) / 6 + sum(g) / 2
    a += r + sum(v * p for v, p in zip(g, G[1:]))
    return W, a, h, r


def prices(a, n):
    # The upstream verifier assigns 51 to its leftmost interval. Shift the
    # tested polynomial by 180 on this interval to use the verified 231.
    rows = original_prices(a, n)
    shifted = original_prices(a - 180, n)
    cut = c(-95)
    pieces = [t for t in shifted if t[0][1] <= cut] + [
        t for t in rows if t[0][0] >= cut
    ]
    assert pieces[0][0][0] == -1 and pieces[-1][0][1] == c(51)
    assert all(x[0][1] == y[0][0] for x, y in zip(pieces, pieces[1:]))
    return pieces


original_prices = si.prices


def check(path, n, borrow, eps, floor):
    assert json.loads(Path(path).read_text())["n"] == n
    saved = si.compose, si.charges, si.prices
    si.compose = compose
    si.prices = prices
    si.charges = list(payments())
    assert si.charges[0][0] == -1 and si.charges[-1][1] == c(51)
    assert all(x[1] == y[0] for x, y in zip(si.charges, si.charges[1:]))
    try:
        return si.check(Path(path), eps, floor, n, borrow)
    finally:
        si.compose, si.charges, si.prices = saved


def free77():
    # Keep the precise old value at the limiting count, including rounding.
    value = si.check(si.here / "free77.json", Q(180, 10**6), 2104, 77, 0)
    return value
