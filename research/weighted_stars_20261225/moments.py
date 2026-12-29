"""Exact checks of the new one-variable inequalities. No optimization imports."""

import sys
from pathlib import Path

from flint import arb, ctx
from flint import fmpq as Q
from flint import fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compact_profiles_20261212.verify import rational

if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions enabled.")


def dyadic(pair):
    """Parse the two binary64 terms separately, then add in Q."""
    assert len(pair) == 2
    return sum(rational(float.fromhex(x)) for x in pair)


def basis(n, d, normalized):
    x = Poly([0, 1])
    v = [Poly([1]), x if normalized else (n - 2) * x]
    for k in range(1, d):
        m = 2 * k + n - 2
        if normalized:
            v.append((m * x * v[-1] - k * v[-2]) / (n - 2 + k))
        else:
            v.append((m * x * v[-1] - (n - 3 + k) * v[-2]) / (k + 1))
    return v[: d + 1]


def dot(v, w):
    assert len(v) == len(w)
    return sum(a * b for a, b in zip(v, w))


def radial_diagonal(data):
    """Compute b11 + W(t,t,1) and retain the degree-zero pole block."""
    n, d = data["dim"], data["d_bv"]
    b = dyadic(data["b"]["b11"])
    assert b > 0 and len(data["G"]) == d + 1
    D = Poly([b])
    for k, block in enumerate(data["G"]):
        Y = basis(n + 2 * k, d - k, False)
        assert block["k"] == k and block["order"] == len(Y)
        G = [[dyadic(a) for a in row] for row in block["entries"]]
        assert len(G) == len(Y) and G == list(map(list, zip(*G)))
        if k == 0:
            G0, Y0 = G, Y
        D += Poly([1, 0, -1]) ** k * dot(Y, [dot(row, Y) for row in G])
    return b, D, G0, Y0


def negative(P, lo, hi):
    """Taylor bounds in rational subintervals, using outward Arb enclosures."""
    from flint import arb_poly

    assert lo < hi
    ctx.prec = 384
    A = arb_poly(P)
    stack = [(lo, hi, 0)]
    while stack:
        a, b, depth = stack.pop()
        mid = (a + b) / 2
        shifted = A(arb_poly([arb(mid), arb((b - a) / 2)]))
        if shifted(arb(0, 1)) < 0:
            continue
        assert shifted[0] < 0 and depth < 60, (float(mid), shifted[0])
        stack.extend([(a, mid, depth + 1), (mid, b, depth + 1)])


def check(data, star, n, P, R):
    """Return the two exact endpoint costs and the squared radius threshold."""
    assert data["dim"] == n and data["format"] in (
        "calistra_bv3_exact_certificate_v1",
        "bv3_exact_certificate_v1",
    )
    c = rational(float.fromhex(data["s0_hex"]))
    tau = 1 / (2 * (1 - c))
    assert 1 < tau < 2
    delta = (tau - 1) * (2 - tau) / (2 * tau**2)
    theta = (1 - R) / 2 - Q(1, 10**6)
    assert -1 < theta < c - delta < c
    b, D, G, Y = radial_diagonal(data)
    a = list(map(Q, star["a"]))
    beta = Q(star["beta"])
    credit = Q(star["credit"])
    assert beta > 0 and credit >= 0 and a and min(a) >= 0
    A = dot(a, basis(n, len(a), True)[1:])
    assert A(1) == sum(a)
    E = []
    costs = []
    for pole in star["poles"]:
        ell, *v = map(Q, pole)
        Gv = [dot(row, v) for row in G]
        E.append(1 + A + beta * D + 2 * (ell + dot(Gv, Y)))
        costs.append(1 + A(1) + (ell**2 / b + dot(v, Gv)) / beta)
    outer, inner = E
    negative(outer + credit * P, -1, theta)
    negative(inner + credit * P, -1, theta)
    negative(outer, theta, c)
    negative(inner, theta, c - delta)
    negative(outer + Poly([c, -1]) * (inner - outer) / delta, c - delta, c)
    return tau, costs


def allowance(data, star, n, P, R):
    tau, (outer, inner) = check(data, star, n, P, R)
    scale = Q(star["scale"])
    assert 0 < inner <= outer < 2 * scale
    # Use small rationals, rounding each allowance down and the charge up.
    q = 10**32
    g0 = ((2 * scale - outer) * q / scale**2).floor() / Q(q)
    g1 = ((2 * scale - inner) * q / scale**2).floor() / Q(q)
    q = 10**44
    loss = (Q(star["credit"]) * q / scale**2).ceil() / Q(q)
    assert 0 < g0 <= g1 and loss >= 0
    return tau, g0, g1, loss
