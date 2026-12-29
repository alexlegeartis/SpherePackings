"""Prove a Fourier sign on the whole half line using integer arithmetic."""

from fractions import Fraction as F
from math import comb, factorial, isqrt, prod

R = F(11, 2)
X = 40
H = 10**9
Q = 200
BITS = 96
UNIT = 1 << BITS
ORDER = 900
J = 56


def omega_bound(n, z):
    a, b = 1, F(1) / z
    for d in range(3, n, 2):
        a, b = b, d * (d - 2) * (a + b) / (z * z)
    return b


def coefficients(data):
    q = [s for s, v in data]
    moment = [w for s, w in data]
    den = H
    seq = []
    for k in range(ORDER // 2 + 1):
        num = (23 + 2 * k) * sum(moment[:-1]) + 23 * moment[-1]
        seq.append(num * UNIT // (den * (23 + 2 * k)))
        moment = [-v * s * X * X for v, s in zip(moment, q)]
        den *= Q * 2 * (k + 1) * (23 + 2 * k)
    return seq


def local(seq, center):
    # Integer lower approximations to coefficients of the translated polynomial.
    out = []
    for j in range(J + 1):
        acc = 0
        for k in range(ORDER // 2, (j - 1) // 2, -1):
            acc = acc * center * center // (X * X) + seq[k] * comb(2 * k, j)
        if j % 2:
            acc = acc * center // X
        out.append(acc // (X**j))
    return out


def bernstein(c):
    w = [x * factorial(j) * factorial(J - j) for j, x in enumerate(c)]
    return [sum(comb(i, j) * w[j] for j in range(i + 1)) for i in range(J + 1)]


def positive(b, depth=0):
    if min(b) > 0:
        return depth
    if depth >= 24 or min(b[0], b[-1]) <= 0:
        raise ValueError(f"not certified at depth {depth}, endpoints {b[0]}, {b[-1]}")
    left, right = [], []
    for k in range(J, -1, -1):
        left.append(b[0] << k)
        right.append(b[-1] << k)
        b = [x + y for x, y in zip(b, b[1:])]
    return max(positive(left, depth + 1), positive(right[::-1], depth + 1))


def check_radial(shells, vol):
    # shells holds total vector weights in units of 1/H, indexed by squared norm.
    data = [(0, H)]
    remainder = F(0)
    for norm, weight in sorted(shells.items()):
        s = norm * Q
        assert s.denominator == 1 and 4 <= norm <= R * R and weight > 0
        data.append((int(s), weight))
        u = F(isqrt(int(s) * Q), Q)
        remainder += weight * omega_bound(23, X * u)
    remainder += vol * omega_bound(25, X * R)
    assert 5 * remainder < H
    data.append((int(R * R * Q), -vol))
    mass = F(sum(abs(w) for s, w in data), H)
    # Error in orders above ORDER and remainders in degree J at each center.
    a = R * X
    err = mass * (
        a ** (ORDER + 1) / factorial(ORDER + 1) / (1 - a / (ORDER + 2))
        + R ** (J + 1) / factorial(J + 1)
    )
    assert a < ORDER + 2 and err < F(1, 10**10)
    seq = coefficients(data)
    levels = []
    for center in range(X):
        c = local(seq, center)
        c[0] -= UNIT // 10000 + 1
        try:
            levels.append(positive(bernstein(c)))
        except ValueError as e:
            raise ValueError(f"failed at x in [{center},{center + 1}]") from e
    print(
        "  Fourier check: compact part > 0.000099, max subdivision depth",
        max(levels),
        ", tail > 0.8",
    )
    # Machin's identity gives pi < 3.141593.
    high = F(3141593, 10**6)

    def atan(k, m):
        return sum(F((-1) ** i, (2 * i + 1) * k ** (2 * i + 1)) for i in range(m))

    assert 16 * atan(5, 9) - 4 * atan(239, 4) < high
    ball = F(2**12, prod(range(1, 24, 2))) * high**11
    return F(vol, H) / (ball * R**23)
