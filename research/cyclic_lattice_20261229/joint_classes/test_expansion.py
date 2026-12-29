"""Spot checks of the exact polynomial expansion against direct feature evaluation.

These checks aid code review. The domain-wide verification is in verify_joint.py.
"""

from fractions import Fraction as Q

from verify_joint import HERE, Joint, charge


def chebyshev(t, m):
    v = [1, t]
    while len(v) < m:
        v.append(2 * t * v[-1] - v[-2])
    return v[:m]


def bilinear(A, u, v):
    return sum(x * y * c for row, x in zip(A, u, strict=True) for y, c in zip(v, row, strict=True))


def evaluate(poly, t):
    return sum(c * t**i for i, c in enumerate(poly))


def check(path):
    r = Joint(path)
    B, A = r.B

    def u(x):
        if x < 2:
            return chebyshev(2 * x - 3, r.ks) + [0] * r.kl
        t = (x - 2) / r.tau
        return [0] * r.ks + [(1 - t) ** r.power * z for z in chebyshev(2 * t - 1, r.kl)]

    def diagonal(x):
        a = u(x)
        val = (bilinear(B, [1] + a, [1] + a) - B[0][0]) / Q(2) + x * x * bilinear(A, a, a) / 8
        assert val == evaluate(r.Ds if x < 2 else r.Dl, x)
        if x >= 2:
            t = (x - 2) / r.tau
            corr = sum(D[-1][-1] * z * z for D, z in zip(r.occ, (1, t, t * (1 - t))))
            assert val - corr * (1 - t) ** (2 * r.power) / 2 == evaluate(r.empty, x)
        return val

    for v in (Q(1), Q(3, 2), Q(7, 4), Q(2), 2 + r.tau / 2, 2 + r.tau):
        diagonal(v)
    for tri in (False, True):
        poly = charge(r, tri)
        for x, y, z in [
            (Q(1), Q(1), Q(7, 4) if tri else Q(0)),
            (Q(17, 16), Q(9, 8), Q(15, 8) if tri else Q(2, 3)),
        ]:
            a = z if tri else 2 + (x + y - 2) * z
            b = 2 * (x + y) - a
            assert b <= 2 + r.tau
            cost = bilinear(B, [0] + u(a), [0] + u(b))
            cost += (r.n * (x - y) ** 2 - a * b) * bilinear(A, u(a), u(b)) / (4 * (r.n - 1))
            if tri:
                cost += diagonal(b)
            direct = (x * y * (z if tri else 1)) ** r.p * cost
            assert direct == sum(c * x**i * y**j * z**k for (i, j, k), c in poly.items())


if __name__ == "__main__":
    files = sorted((HERE / "certificates").glob("*.json"))
    for path in files:
        check(path)
    print("PASS exact feature and polynomial comparisons for", len(files), "certificates")
