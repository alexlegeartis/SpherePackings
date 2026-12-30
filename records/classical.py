"""Rational upper enclosures for classical geometric bounds in dimensions 1–96."""
from functools import cache
from math import comb, factorial, isqrt

from history import DIMS, Q, unit_ball_squared
from verify_to96 import atan_interval

PI_HI = 16*atan_interval(5, 48)[1] - 4*atan_interval(239, 16)[0]


def root_up(x, n=2):
    scale = 10**55
    a = x.numerator * scale**n // x.denominator
    if n == 2:
        return Q(isqrt(a)+1, scale)
    lo, hi = 0, 1 << ((a.bit_length()+n-1)//n)
    while hi-lo > 1:
        m = (lo+hi)//2
        if m**n <= a:
            lo = m
        else:
            hi = m
    return Q(hi, scale)


def volume(d, center_squared):
    return root_up(unit_ball_squared(d, PI_HI) * center_squared)


@cache
def simplex():
    # S = sum T_i², T uniform on the (d-1)-simplex. The binomial series
    # for (1-(1-S)/2)^(-d/2) is positive. Bound the omitted tail by a
    # geometric series using 0 <= 1-S <= 1.
    K = 212
    factors = [[comb(k, j)*factorial(2*j) for j in range(k+1)] for k in range(K+1)]
    a = [1]+[0]*K
    results = {}
    for d in DIMS:
        a = [sum(v*a[k-j] for j, v in enumerate(row)) for k, row in enumerate(factors)]
        f = factorial(d+2*K-1)
        den = f // factorial(d-1)
        moments = [x*f//factorial(d+2*k-1) for k, x in enumerate(a)]
        # Forward differences give den E[(1-S)^m] without cancellation.
        acc, c = 0, 1
        for m in range(K+1):
            acc = 8*acc + c*moments[0]
            c, rem = divmod(2*(d+2*m)*c, m+1)
            assert rem == 0
            moments = [x-y for x, y in zip(moments, moments[1:])]
        ratio = max(Q(1, 2), Q(d+2*K, 4*K+4))
        tail = Q(c, 8**(K+1))/(1-ratio)
        results[d] = Q(d+1, 2**d)*(Q(acc, den*8**K)+tail)
    return results


def levenshtein96():
    # Witness above the first positive zero of J_48. The normalized series
    # starts at 1. Its decreasing alternating tail after term 128 is negative.
    x = Q(55028330300, 10**9)
    term = total = Q(1)
    for k in range(1, 129):
        term *= -x*x/(4*k*(48+k))
        total += term
    assert total < 0 and x*x < 4*129*(48+129)
    return (x/4)**96 / factorial(48)**2
