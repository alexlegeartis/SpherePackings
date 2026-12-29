"""Refined angle estimates for 5D through 7D. Use with the pinned sp2 tree."""

import sys
from hashlib import sha256
from math import comb
from pathlib import Path

from flint import arb, ctx
from flint import fmpq as Q

if not __debug__:
    raise RuntimeError("Enable assertions.")

SP2 = "fcd7f658e7b1b15bf1811608e59fe8775300dc1a"
P = {5: Q(855, 100), 6: Q(813, 10), 7: Q(925)}
# a32/FINAL.md (full rational minimum, rounded down here), a44/d6/refined,
# and the a32/local.md 7D inequality, respectively.
CROP = {5: Q(1044063537770182, 10**14), 6: Q(1291265262609051, 10**14)}
PARAMETERS = {
    # mu, nu, K, H, J, long correction
    5: (Q(15, 2), Q(57, 5), Q(263, 50), Q(46, 25), Q(46, 25), Q(0)),
    6: (Q(1101, 20), Q(71, 5), Q(379, 100), Q(1891, 1000), Q(97, 50), Q(211)),
}
KAPPA = Q(309, 1000)
assert (1 + 4 * KAPPA) ** 2 < 5


def inputs(root):
    path = Path(root).resolve() / "sprint" / "a39"
    for name, digest in (
        ("kernel", "6b969d5657433d25b39b7ee6b0764c59cef53c0c62d134037c9beccaf9ee65e1"),
        ("seven", "01e5a73f6eeae6e624974b76ce098864908624b0c4e40dd903200becc9b37ef5"),
    ):
        assert sha256((path / (name + ".py")).read_bytes()).hexdigest() == digest
    sys.path.insert(0, str(path))
    import kernel
    import seven

    for module in (kernel, seven):
        assert Path(module.__file__).resolve().parent == path
    return kernel, seven


def angular_error(K, pi_upper):
    gamma = (K - 1) * pi_upper / (10 * K)
    assert 0 < gamma < 1
    return gamma**2 / (3 * (1 - gamma**2))


def inverse_factor(t, u):
    # Bound t B_ij / (lambda_i lambda_j) over t <= min(lambda_i,lambda_j) <= u.
    f = Q(1457, 250)
    assert (f - 3) ** 2 < 8
    if u <= Q(17, 10) * t:
        return min(1, u * (2 * u - t) / (u - t))
    return min(1, f * t)


def short_cost(n, x, y, ker):
    """Bound the signed dihedral assignment on [x,y], in millionths."""
    mu, nu, K, *_ = PARAMETERS[n]
    h, count = n - 1, n + 1
    eta = nu if n == 5 else -mu / 8
    s = angular_error(K, ker.pi1)
    t, tmax = 1 - y / 2, 1 - x / 2
    u = (1 - h * t) / 2
    b = ker.U(ker.U(y))
    delta = b - ker.a[n - 2]
    limit = h * h * delta
    r = h * h * (y - ker.a[n - 2])
    v = 2 * h * h * (2 - y)
    assert 0 < limit < r and mu + eta * r > 0
    slope = nu + (K - 1) * (1 - KAPPA) * eta
    residue = KAPPA * v * (K - 1) * (mu + eta * r)

    def tangent(f):
        M, N = mu + nu * f, (K - 1) * (mu + eta * f)
        return M + N - N * KAPPA * (1 + v / (r - f)), slope - residue / (r - f) ** 2

    at = min(limit, max(0, r - ker.root(residue / slope))) if slope > 0 else Q(0)
    val, grad = tangent(at)
    cap = max(s * (mu + nu * limit), val - grad * at, val + grad * (limit - at))
    rho = inverse_factor(t, u)
    trace_lo = Q(n * n, count) / y
    trace_hi = (count * u / (t * (1 + count * (u - t))) - 1 / (count * tmax)) / 2
    assert trace_hi >= trace_lo
    lead = cap * (1 - rho) * n / (4 * count * t)
    lead += max(D * (rho * cap - mu) / 2 for D in (trace_lo, trace_hi))

    # Minimize L(m,d)/m on each edge interval. The error now lives
    # only in the positive-cosine term, so L uses the full trace.
    A, B = 1 / (h * y), 1 / (2 * t)
    C = 1 / (2 * tmax * (2 * u - t))
    edge = 4 * (1 - t / u)
    assert 0 < edge < min(4, r)
    rates = []
    for i in range(160):
        lo, hi = edge * i / 160, edge * (i + 1) / 160
        discount = 0
        if 0 < lo <= limit:
            value, derivative = tangent(lo)
            if derivative < 0:
                assert 4 * b - 4 - lo > 0
                bound = limit - max(0, lo - 2 * h * delta) ** 2 / (4 * b - 4 - lo)
                assert bound > 0
                discount = min(
                    -derivative, (cap - value) / lo, (cap - s * mu) / bound - s * nu
                )
                assert discount >= 0
        det = 16 * u * u - u * (4 + hi) * (tmax + 2 * u)
        upper = 2 * u
        if det > 0:
            upper = min(upper, 4 * u * (tmax + 2 * u) / (4 * u + ker.root(det)))
        assert upper >= 2 * t
        g = (4 - hi) / 8
        D = A * (h - 1) ** 2
        # The unconstrained minimum is either at the kink or at the
        # stationary point of one of the two branches. Enclose it.
        left = ker.root(D / (A + B + C * g))
        right = ker.root(D / (A + B))
        m = max(2 * t, min(upper, max(left, min(tmax / g, right))))
        value = (
            D / (m + ker.eps)
            + (A + B) * m
            + 2 * A * (h - 1)
            - B
            + C * max(0, m * g - tmax)
        )
        rates.append(nu * value + discount * max(0, value))
    return lead + max(-2 * min(rates) * (1 - count * w) for w in (t, tmax))


def feasible_short(n, x, y, ker):
    """Intersect the intervals of permissible reciprocal multipliers."""
    target = P[n] + short_cost(n, x, y, ker)
    if target <= 0:
        return 1
    R = ker.R[n]
    if x <= R or ker.U(y) > x:
        return 0
    d0, b0, c0 = ker.a[n - 3 : n]
    bmax = ker.U(ker.U(y))
    assert 40 * (y - R) <= 23 * (y - d0)
    t = ker.root((R - d0) / (y - d0))
    factor = min(1, (R - d0) / (ker.U(bmax) - d0))
    factor *= 3 * (1 - 1 / (1 + t + t * t)) * ker.slope(n - 2, bmax) / (2 * (y - d0))
    assert factor >= 0

    def constraint(a, b):
        db = min((c - c0) * ker.slope(n - 1, c) for c in (a, b))
        lhs = ker.strip(n, min(R, b0 + db), a, x) * (1 + factor * db) - target
        w = (1 / max(ker.root(max(0, 1 - b / x)), (2 - y) / y) - n) / (n + 1)
        return (a, b, lhs, w)

    parts = [constraint(c0, ker.U(y))]
    for _ in range(150):
        multiplier = max([Q(0)] + [v / w for _, _, v, w in parts if w < 0])
        problem = [z for z in parts if z[2] < multiplier * z[3]]
        if not problem:
            return len(parts)
        split = [min(problem, key=lambda z: z[2] - multiplier * z[3])]
        if multiplier:
            split.append(
                next(z for z in parts if z[3] < 0 and z[2] == multiplier * z[3])
            )
        for z in split:
            a, b = z[:2]
            if b - a < Q(1, 10**10):
                return 0
            mid = (a + b) / 2
            parts.remove(z)
            parts.extend([constraint(a, mid), constraint(mid, b)])
    return 0


def transitions(n, q, correction, ker):
    mu, nu, K, H, *_ = PARAMETERS[n]
    eta = nu if n == 5 else -mu / 8
    b0, c0 = ker.a[n - 2 : n]
    stack = [(b0, ker.U(ker.U(H)), c0, ker.U(H), 0)]
    accepted = 0
    while stack:
        i, j, l, r, depth = stack.pop()
        j, l = min(j, ker.U(r)), max(l, 4 / (4 - i))
        if i > j or l > r:
            continue
        assert depth < 55 and r < q
        pairs = [
            (mu + nu * f, (K - 1) * (mu + eta * f))
            for f in (0, (n - 1) ** 2 * (j - b0))
        ]
        directions = [N / M for M, N in pairs]
        if eta < 0:
            directions.append(ker.root(-5 * (K - 1) * eta / (4 * nu)))
        bound = min(
            max((4 * z * z * M + 5 * N) / (4 * z + 5) ** 2 for M, N in pairs)
            for z in directions
        )
        Z = (H - i) / (4 - H - i)
        gap = ker.angle(Z * Z / (1 - Z * Z))[1]
        assert 0 < gap < ker.pi0 / 2
        price = min(bound, pairs[-1][0] * gap / (ker.pi0 / 2 - gap))
        area = ker.root((q - r) * max(l - j, (2 - r) ** 2 / r))
        turn = ker.angle((q - r) / (r - i))[0]
        goal = (
            P[n]
            + correction * (1 / ker.root(1 - r / q) - n) / (n + 1)
            + price * (ker.pi1 - turn) / area
        )
        if (
            ker.strip(n, min(i, ker.R[n]), l, q) >= goal
            or ker.triangle(n, (i, l, q), 8) >= goal
        ):
            accepted += 1
        elif r - l > j - i:
            m = (l + r) / 2
            stack += [(i, j, l, m, depth + 1), (i, j, m, r, depth + 1)]
        else:
            m = (i + j) / 2
            stack += [(i, m, l, r, depth + 1), (m, j, l, r, depth + 1)]
    return accepted


def verify_small(n, ker):
    mu, nu, K, H, J, L = PARAMETERS[n]
    b, c, a = ker.a[n - 2 : n + 1]
    assert 0 < min(mu, nu) and 1 < K and a < H <= J <= ker.top[n]
    assert b < ker.R[n] < H and 0 <= L and (n - 1) ** 2 * (H - b) < 8
    assert ker.strip(n, b, c, J) > P[n]
    assert ker.strip(n, b, ker.U(H), H) > P[n] + L * (1 / ((n + 1) * (1 - J / 2)) - 1)
    count = transitions(n, H, L, ker)
    if H < J:
        count += transitions(n, J, Q(0), ker)
    stack = [(a, H, 0)]
    boxes = 0
    while stack:
        x, y, depth = stack.pop()
        assert depth < 26, (n, x, y)
        num = feasible_short(n, x, y, ker)
        if num:
            boxes += num
        else:
            mid = (x + y) / 2
            stack += [(x, mid, depth + 1), (mid, y, depth + 1)]
    return boxes, count


def verify_seven(ker, v):
    # Use the pinned a39 box routines with a different dihedral majorant.
    v.P, v.mu = P[7], Q(419)
    v.z0 = (v.K - 1) * v.k / v.K
    s = angular_error(v.K, ker.pi1)
    q1 = Q(183, 100)
    assert v.M(v.A) > s and v.M(q1) > s + Q(112, 9) * (q1 - v.A)
    assert v.k == KAPPA and 0 < v.z0 < Q(1, 7)
    assert v.M(q1) > 1 and v.K * (1 - v.z0) > max(1, 7 * (q1 - v.B))
    assert v.A < q1 < v.H and v.A < v.I < v.H < v.J < 2
    assert min(v.alpha, v.eta, v.mu) > 0

    def goal(y):
        t = 1 - y / 2
        rho = inverse_factor(t, (1 - 6 * t) / 2)
        assert v.M(y) > 0 and rho * v.M(y) < 1
        return v.P + v.mu * Q(7, 16) * (
            (rho * v.M(y) - 1) * 7 / y + (1 - rho) * v.M(y) / (2 - y)
        )

    v.goal = goal
    v.conditioned = 0
    short = v.short(v.A, v.I)[1]
    assert ker.triangle(7, (v.S, v.B, v.C, v.J), 11) > v.P
    total = 0
    for x, y, l, r, mode in (
        (v.I, v.H, v.C, ker.U(v.H), "mid"),
        (v.J, v.J, v.C, ker.U(v.H), "tail"),
        (v.H, v.J, ker.U(v.H), ker.U(v.J), "other"),
        (v.H, v.J, v.C, ker.U(v.H), "transition"),
    ):
        total += v.boxes(x, y, l, r, v.B, ker.U(r), mode)
    return short, total


def density(n):
    ctx.prec = 256
    pi = arb.pi()
    vol = pi ** (arb(n) / 2) / (1 + arb(n) / 2).gamma()
    rhs = 1 - P[n] / 10**6
    if n in CROP:
        return rhs * vol / CROP[n]
    assert n == 7
    radius = Q(81, 50)
    tail = Q(comb(2000, 3), 2) * (radius - 1 - 4 / (12 - Q(2355, 1000) ** 2)) ** 5
    loss = Q(106613798993, 10**10) + tail + Q(2435455380809, 125000000000000)
    gain = Q(135844, 10**8)
    linear = arb(radius) ** Q(7, 2) - (loss - gain) / vol
    quad = (4 * pi / 7) ** Q(7, 2) * Q(16803837047543, 200000000000000) / vol**2
    assert linear > 0 and quad > 0
    return 2 * rhs / (linear + (linear**2 + 4 * quad * rhs).sqrt())


def replay(n, root):
    kernel, seven = inputs(root)
    counts = verify_seven(kernel, seven) if n == 7 else verify_small(n, kernel)
    return n, counts, density(n).str(22)
