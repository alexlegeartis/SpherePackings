"""Exact contact verification for a finitely jammed variant of the 577 motif."""
from itertools import combinations
from math import isqrt
from slabs11 import FULL, MATCH, witt


def check(ok):
    if not ok:
        raise ArithmeticError("failed locked 11D certificate")


# All intervals have endpoints in units of S**(-1). Integer arithmetic
# gives outward bounds, and defining equations certify exact contacts.
S = 10**12


def circle(x):
    # Parametrize (1-b)^2+(1-t)^2=1 by r = x/S.
    d = S*S+x*x
    v, w = 2*x*x*S, (S-x)**2*S
    return (v//d, -(-v//d)), (w//d, -(-w//d))


def chain():
    # The first contact is with the preceding matching at distance sqrt(2)
    # in both the horizontal and axial directions.
    v = isqrt(2*S*S)-S
    check((S+v)**2 < 2*S*S < (S+v+1)**2)
    b, t = (v, v+1), (0, 0)
    out = [(b, t)]
    for left, right in [(50353239, 50353240), (46670920, 46670940),
                        (40764900, 40765200)]:
        lo, hi = left*S//10**8, right*S//10**8
        b0, t0 = circle(lo)
        b1, t1 = circle(hi)
        check(0 < lo < hi < S)
        check((2*S+b0[1]-b[0])**2 + (t0[1]+t[1])**2 < 4*S*S)
        check((2*S+b1[0]-b[1])**2 + (t1[0]+t[0])**2 > 4*S*S)
        b, t = (b0[0], b1[1]), (t1[0], t0[1])
        check(S//4 < b[0] <= b[1] < S//2 and 0 < t[0] <= t[1] < S//3)
        out.append((b, t))
    return out


def motif(locked):
    q, o = witt()
    # (height interval, binary base, signed displacement in coordinate 0,
    #  mobile index or -1)
    points = []
    for z in range(16):
        for x in (o if z % 2 else q+MATCH):
            points.append(((S*z, S*z), x, (0, 0), -1))
    first = []
    if locked:
        for i, (b, t) in enumerate(chain()):
            z = tuple((2*i-1)*S+x for x in b)
            dx = (-t[1], -t[0]) if i % 2 else t
            first.append((z, FULL, dx, i))
    else:
        for i, (h, x) in enumerate([(-585, 1), (1406, -195),
                                    (3361, 230), (5292, -293)]):
            z, d = h*S//1000, x*S//1000
            first.append(((z, z), FULL, (d, d), i))
    points += first + [((7*S, 7*S), FULL ^ 2, (0, 0), 4)]
    for (lo, hi), word, dx, i in reversed(first):
        points.append(((14*S-hi, 14*S-lo), word, dx, 8-i))
    check(len(points) == 577)
    return points


def verify(locked):
    points = motif(locked)
    above, below = [0]*577, [0]*577
    degree = [20]*577
    for i, j in combinations(range(577), 2):
        (a, b), x, (u, v), k = points[i]
        (c, d), y, (w, r), l = points[j]
        for glide in (-1, 0, 1):
            lo, hi = c-b+glide*16*S, d-a+glide*16*S
            if lo > 2*S or hi < -2*S:
                continue
            if hi < 0:
                p, q = -hi, -lo
            else:
                check(lo >= 0)
                p, q = lo, hi
            diff = x ^ y ^ (FULL if glide else 0)
            h = (diff >> 1).bit_count()
            # The absolute difference in the two signed displacements.
            e, f = max(0, w-v, u-r), max(abs(w-v), abs(r-u))
            check(e <= f < S)
            if diff & 1:
                e, f = S-f, S-e
            lower = p*p+h*S*S+e*e
            upper = q*q+h*S*S+f*f
            if lower > 4*S*S:
                continue
            if lower != upper:
                check(locked and lower <= 4*S*S <= upper)
                if k >= 0:
                    # Only consecutive elements on one side of the midpoint.
                    check(glide == 0 and k+1 == l and k in (0, 1, 2, 5, 6, 7))
                    check(diff == 0 and v*w <= 0 and u*r <= 0)
                elif l in (0, 8):
                    # End against the opposite matching. Height sqrt(2).
                    check(diff.bit_count() == 2 and glide == (1 if l == 0 else -1))
                    check(a == b == (14*S if l == 0 else 0))
                    check((l == 0 and lo > 0) or (l == 8 and hi < 0))
                else:
                    # Interior against the even row. Horizontal cost
                    # 3+(1-t)^2 and axial cost (1-b)^2.
                    check(l in (1, 2, 3, 5, 6, 7) and glide == 0)
                    check(a == b == (2*l if l < 4 else 2*l-2)*S)
                    check(h == 3 and diff & 1)
            else:
                check(lower == 4*S*S)
            check(f < S or e == f == S)
            mult = 1 << (h+int(e == S))
            degree[i] += mult
            degree[j] += mult
            if lo > 0:
                above[i] += mult
                below[j] += mult
            elif hi < 0:
                above[j] += mult
                below[i] += mult
            else:
                check(lo == hi == 0)
    if locked:
        check(min(above) > 0 and min(below) > 0)
        check((min(degree), max(degree)) == (41, 566))
        check(degree[-9:] == [41, 118, 118, 117, 500, 117, 118, 118, 41])
    else:
        check(sum(d == 20 for d in degree) == 8)
    print("Locked" if locked else "Reference", "mobile contacts:", degree[-9:])
    print("Range", min(degree), max(degree), "minimum above/below", min(above), min(below))


if __name__ == "__main__":
    verify(False)
    verify(True)
    print("PASS 577 representatives, minimum squared distance 4.")
