"""A moment bound with the full regular distribution retained."""

from fractions import Fraction
from itertools import product
from math import factorial, comb
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as P
from core import X, nonnegative


def moment(n):
    ans = Q(0)
    for i in range(n + 1):
        for j in range(n + 1 - i):
            for k in range(n + 1 - i - j):
                ex = (i, j, k, n - i - j - k)
                prod = Q(factorial(n) * 6, factorial(3 + 2 * n))
                for a in ex:
                    prod *= Q(factorial(2 * a), factorial(a))
                ans += prod
    return ans


def check(verbose=True):
    # H(z) is the uniform beta integral after a quadratic lower bound on
    # sqrt(1+(1-z)*t). E[t]=8/11 and E[t^2]=(8/11)(10/13).
    assert Q(4, 11) > Q(36, 100) and Q(10, 143) < Q(8, 100)
    z = X
    H = z**4 * (1 + Q(36, 100) * (1 - z) - Q(8, 100) * (1 - z) ** 2)
    nonnegative(H.derivative(), Q(0), Q(1))
    nonnegative(4 - H.derivative(), Q(0), Q(1))
    # t = sum X_i^2 on a uniform 3-simplex.
    # c=.09*(12.5*t-2.5)=4(1-z)/z^2. Construct a lower polynomial in t.
    a = Q(9, 8)
    b = Q(9, 40)
    nodes = [Q(v, 1000) for v in [975, 953, 919, 879]]
    L = []
    R = []
    for h in nodes:
        u = (4 * (1 - h) / h**2 + b) / a
        deriv = 4 * (h - 2) / (a * h**3)
        L.append([u**j for j in range(8)])
        R.append(H(h))
        L.append([j * u ** (j - 1) * deriv for j in range(8)])
        R.append(H.derivative()(h))
    poly = P((M(L).inv() * M([[r] for r in R])).entries())
    numerator = H * z**14 - sum(
        poly[j] * z ** (14 - 2 * j) * ((4 * (1 - z) + b * z**2) / a) ** j
        for j in range(8)
    )
    for h in nodes:
        numerator, r = divmod(numerator, (z - h) ** 2)
        assert not r
    assert 4 * (1 - Q(4, 5)) > Q(9, 10) * Q(4, 5) ** 2
    nonnegative(numerator, Q(4, 5), Q(1))
    avg = sum(poly[j] * moment(j) for j in range(8))
    assert moment(1) == Q(2, 5)
    v = (
        2
        * Q(9, 100) ** 4
        * Q(3, 10)
        * 10**6
        * avg
        / (945 * Q(5591, 10000) * Q(2, 5) ** 4)
    )
    if verbose:
        print("lower mean", float(avg), "regular factor", float(v), flush=True)
    assert Q(5591, 10000) ** 2 > Q(5, 16)
    assert v > Q(2421, 1000)
    # Comparison with a distorted configuration. Use the same height and
    # determinant estimates as in a31/PLUS. Let E denote the distortion.
    r = Q(1, 28)
    k = Q(227, 20)
    assert Q(14, 5) / (2 * (1 - Q(14, 5) * r)) <= Q(156, 100)
    assert Q(2, 5) + Q(156, 100) * r < Q(456, 1000)
    assert Q(156, 100) / (Q(2, 5) * (Q(2, 5) - Q(156, 100) * r)) <= k
    assert Q(3211, 100) ** 2 > 4 * Q(5, 2) * 2 * k**2 * Q(2, 5)
    loss = (5 + Q(3211, 100) + 2 * k**2 * r * Q(2, 5)) / (1 - 2 * r)
    assert loss < 45
    assert (
        Q(8, 10)
        + Q(92, 100)
        + Q(9, 2) * Q(456, 1000) / Q(9, 100)
        + Q(9, 100) * loss / avg
        < 31
    )
    assert Q(2421, 1000) - Q(7, 5) * Q(11, 1000) > Q(2405, 1000)
    assert 2160 * Q(2405, 24000) + 31 * Q(2421, 1000) * 36 < 3000
    assert 8 * 144 * Q(2405, 24000) * Q(17, 4) + 31 * Q(2421, 1000) * 204 < 20000
    return avg, v


if __name__ == "__main__":
    check()
