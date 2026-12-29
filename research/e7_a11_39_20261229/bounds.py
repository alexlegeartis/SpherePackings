"""Exact density comparisons for the two 39D searches. Decimal output is for display."""
from fractions import Fraction as F
from itertools import combinations
from math import sqrt


TARGET = F(3**32, 5 * 2**40)
LIMIT = F(97671, 100000)**2


def check(ok):
    if not ok:
        raise ArithmeticError("failed comparison")


def ratio(m, t=F(1), s=F(1)):
    """Squared ratio at squared minimum eight, squared multipliers t and s."""
    return F(m*m * 2**39, 12 * 2**30) / TARGET / t**28 / s**11


def vertices(inequalities):
    """Minimize the product of powers of the scales by testing all corners."""
    lines = [(1, 0, 1), (0, 1, 1)] + inequalities
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a*e - b*d
        if det:
            t, s = F(c*e - b*f, det), F(a*f - c*d, det)
            if all(x*t + y*s >= z for x, y, z in lines):
                yield t, s


def axial(k):
    """The span bounds are concave minus a convex function of mu."""
    step2 = F(30, 100-k*k)
    h = 6 - step2
    first = F(109, 20)
    middle = F(28, 5)
    lower = [None, None, None, F("5.6774"), F("5.654"), F("5.62")][k]
    upper = [F(x) for x in ("5.77", "5.765", "5.755", "5.73", "5.70", "5.65")][k]

    def gap2(mu):
        return step2*(mu/6)**39

    def span(a, b, depth, count):
        check(a < b)
        for mu in (a, b):
            check(mu-depth >= count**2*gap2(mu))

    span(upper, F(6), h, 1)
    if k == 0:
        span(first, upper, F(27, 5), 2)
    elif k <= 2:
        span(first, middle, F(16, 3), 3)
        span(middle, upper, F(11, 2), 2)
    else:
        span(first, lower, F(16, 3), 3)
        span(lower, upper, F(26, 5), 3)
        # sqrt(x) + 2 sqrt(y) >= 3g, checked without rounding.
        for mu in (lower, upper):
            x, y = mu-F(11, 2), mu-h
            check(min(x, y) >= 0)
            z = 9*gap2(mu)-x-4*y
            check(z <= 0 or 16*x*y >= z*z)


def main():
    check(ratio(2) < LIMIT)
    check(ratio(17, t=F(8, 7)) < LIMIT)
    tmax, smax = F(28, 25), F(33, 25)
    check(max(ratio(12, t=tmax), ratio(12, s=smax)) < LIMIT)
    check(max(6*smax, 4*tmax + 2*smax, 2*tmax + 4*smax) < 8)

    # Each inequality a*t + b*s >= c encodes a pair of centers.
    # Gap 2 has two alternatives. In the second one we know about
    # a pair from the first shell and another from the second.
    cases = [
        (1, 12, [(F(51, 8), F(11, 12), 8)]),
        (2, 6, [(F(47, 8), F(5, 3), 8)]),
        (2, 6, [(6, F(5, 3), 8), (4, F(11, 3), 8)]),
        (3, 4, [(F(44, 8), F(9, 4), 8)]),
        (4, 3, [(F(42, 8), F(8, 3), 8)]),
    ]
    uniform = []
    for gap, m, constraints in cases:
        high = max(ratio(m, t, s) for t, s in vertices(constraints))
        scale = max(F(c, a+b) for a, b, c in constraints)
        value = ratio(m, scale, scale)
        uniform.append(value)
        check(value <= high < LIMIT)
        print(f"Gap {gap}, at most {m} copies, upper ratio {sqrt(high):.12f}")
    check(max(uniform + [ratio(2), ratio(17, F(8, 7), F(8, 7)),
                         ratio(12, t=tmax), ratio(12, s=smax)]) < F(93093, 100000)**2)
    print(f"Equal scales, upper ratio {sqrt(max(uniform)):.12f}")
    check(ratio(6, t=F(19, 18)) > 1)
    print(f"First shell alone at t = 19/18 gives ratio {sqrt(ratio(6,t=F(19,18))):.12f}")

    # Normalization of the independent axial experiment.
    for k in range(6):
        axial(k)
        d = 100 - k*k
        check(F(3, 2)**39 / (729*d * F(30, d)) == TARGET)
    print("All six axial bounds checked for 109/20 <= mu <= 6")
    print(f"Reference center density {sqrt(TARGET):.12f}")


if __name__ == "__main__":
    main()
