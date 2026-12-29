"""Exact bounds for inward steps and transfers between neighboring columns."""
from fractions import Fraction as F
from math import isqrt

from frame import check


def f(x):
    """Upper bound on 1-sqrt(x(2-x)), rounded outwards."""
    check(0 <= x <= 1)
    square = x*(2-x)
    scale = 10**9
    return 1-F(isqrt(int(square*scale**2)), scale)


def one_missing():
    # Bound the next step from one missing signed pair out of 20.
    # m is a bound on the largest sum on a derived tetrad, r on
    # squared radius, e on the best signed projection.
    tested = 0
    target = F('0.3825')
    grid = 20000
    for i in range(8*grid//20, 46*grid//100):
        a, b = F(i, grid), F(i+1, grid)
        r = f(a)**2
        for _ in range(7):
            m = ((1-a)**2+r)/2
            e = ((1+b)**2+r-2)/2
            if e < 0:
                break
            h = max((m+e)/2, (m+8*e)/3)
            r = min(r, h*m)
        else:
            tested += 1
            bounds = [[], []]
            for z in (F(0), target):
                t = f(z)
                # Choose a single convex bound on the entire interval.
                norm = (f(a)+t)**2
                ordered = r + t*t + 2*h*t
                bounds[0].append((2-a+z)**2+norm)
                bounds[1].append((2-a+z)**2+ordered)
            check(min(map(max, bounds)) < 4)
    for z in (F(0), target):
        check((2-F('.46')+z)**2+(f(F('.46'))+f(z))**2 < 4)
    print(f"One missing signed pair, {tested} intervals required the distance test.")


def end_steps():
    # At .4 the endpoint 0 in the next step is possible only at
    # horizontal radius one. The next positive branch starts above .35.
    x = F('.4')
    check((2-x)**2+(f(x)+1)**2 == 4)
    y = F('.35')
    check((2-x+y)**2+(f(x)+f(y))**2 < 4)

    # All signed pairs present. Use 2/sqrt(5) > .894.
    check(5*894**2 < 4*1000**2)
    for r in (F(0), F('.2')):
        u = F('.4142')+F('.235')*r
        check((1+u)**2 <= 2+F('.894')*r-r*r)
        for z in (F(0), F('.4045')):
            check((2-u+z)**2+(r+f(z))**2 < 4)
    for a, low, high in [
            ('.4045', '0', '.35765'),
            ('.35765', '.005', '.28'),
            ('.3825', '.005', '.325')]:
        x = F(a)
        for z in (F(low), F(high)):
            check((2-x+z)**2+(f(x)+f(z))**2 < 4)
    check((2-2*F('.28'))**2 + 4*f(F('.28'))**2 < 4)


def transfer():
    # All constants below are in units of 1/100000.
    check(f(F('.35765')) < F('.23359'))
    check(164735**2 + (23359+90050)**2 < 4*10**10)
    # Any free displacement with norm > .898 has a dominant axis.
    check(3*89800**2 > 10**10)
    check(f(F('.5')) < F('.134'))
    check(88700**2+13400**2 < 89800**2)
    check(f(F('.887')) < F('.0065'))
    for radius, axis in [(89800, 89700), (90050, 89900)]:
        check(axis**2+650**2 < radius**2)
    check(f(F('.897')) < F('.0055'))
    # Distance to the receiving ball center, and interference.
    check(110100**2 + 550**2 < 110200**2)
    check(2*110100**2 < (200000-2*550)**2)
    check(110100**2 + 100000**2 < (200000-2*550)**2)
    check((110100-89700)**2+(2*550)**2 < 4*10**10)
    check(f(F('.325')) < F('.2622'))
    check((200000-32500+550)**2 + 105050**2 + (26220+550)**2 < 4*10**10)
    print("PASS. Inward steps and transverse separation estimates.")


if __name__ == "__main__":
    one_missing()
    end_steps()
    transfer()
