"""Exact arithmetic in DESIGN23.md. The density input also requires check.py."""

from fractions import Fraction as Q
from math import gcd

from check_round import prior
from polynomial import add, angular, mul, power


def zonal_coefficients(poly):
    # Argument of this polynomial is the cosine squared.
    p = list(poly)
    out = []
    for c in reversed(angular(23, len(p) - 1)):
        f = Q(p[len(c) - 1], c[-1])
        out.insert(0, f)
        p = add(p, mul([-f], c))
    assert not any(p) and min(out) > 0
    return out


def moments_at_unit():
    return [Q(4, 23), Q(48, 23 * 25), Q(960, 23 * 25 * 27)]


def test():
    n = 23
    assert prior(23) > Q(14, 5)
    assert Q(14, 5) ** 2 * Q(15, 16) ** n > 1
    assert Q(16 * 5, 14) < 6
    f = mul([0, 1], power([-Q(1, 16), 1], 2), [-Q(1, 4), 1])
    coeff = zonal_coefficients(f)
    assert coeff[0] == Q(1823, 153676800)
    assert sum(f) / coeff[0] == Q(101300625, 1823) < 575 * 97
    p = mul([0, 16], [-1, 16], [-4, 16])
    q = zonal_coefficients(p)
    assert q == [Q(64, 1035), Q(85888, 6003), Q(765952, 1395), Q(18743296, 8091)]
    assert sum(p) / q[0] == 46575 and 46575 == 575 * 81
    a, b, c = moments_at_unit()
    assert [575 * x for x in [a, b, c]] == [100, 48, Q(320, 9)]
    assert [4 * a / 360, -5 * b / 360, c / 360] == mul([Q(2, 575 * 81)], [-15, 4], [-3, 1])
    h = Q(9, 4)
    assert 2300 * (c * h**3 - 5 * b * h**2 + 4 * a * h) / 360 == 1
    assert (b * 9 - a * 3) / 12 == Q(11, 575) and gcd(11, 575) == 1
    # Finite check on possible denominators from the second and sixth moments.
    assert 2300 == 575 * 4 and 3**23 == 94143178827
    assert [u for u in range(1, 97) if u % 81 == 0] == [81]
    for u in range(1, 97):
        for d in range(1, 32):
            if (100 * u) % d or Q(320 * u, 9).numerator % d**3:
                continue
            if (d % 5 == 0) and u % 125 != 0:
                # The numerator of q(4q-15)(q-3) over d^3 is prime to 5.
                continue
            assert d in [1, 2, 4, 8, 16]
            if u != 81:
                for a0 in (1, 2):
                    assert a0 * (4 * a0 - 15 * d) * (a0 - 3 * d) % 3 != 0
            if u % 2:
                assert d in [1, 2, 4]
    assert 32**3 > 320 * 96
    # q=j/4. The third integer-valued moment implies 8 divides j(j-15)(j-12).
    assert [j for j in range(8) if j * (j - 15) * (j - 12) % 8 == 0] == [0, 4, 7]
    permitted = {0, 4, 7}  # units 1/4 modulo 2
    for j in permitted:
        for k in range(8):  # 2 v.w = k/4 modulo 2
            if all((j + k * t + 7 * t * t) % 8 in permitted for t in range(8)):
                assert k % 2 == 0
                t = next(i for i in range(4) if (k + 14 * i) % 8 == 0)
                assert (j + k * t + 7 * t * t) % 8 == 0
    assert (2 * 7) % 8 == 6
    # Polarization for a mixed cubic moment.
    assert Q(320, 9) / 5 == Q(64, 9)
    # Every mixed test with two integer norms and odd twice-pairing fails modulo 4.
    for a0 in range(4):
        for b0 in range(4):
            for m in [1, 3]:
                t = Q(m, 2)
                val = 9 * (Q(64, 9) * (2 * t**3 + 3 * a0 * b0 * t) - 48 * t * (a0 + b0) + 100 * t)
                assert val % 4 == 2
    print("PASS 23D moment identities, dual residues, discriminant argument and sharp shell count")


if __name__ == "__main__":
    test()
