"""Small exact calculations behind the research priorities. No density claim."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt
from pathlib import Path
import csv
import json

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
with (RESEARCH.parent / "records" / "chronology.csv").open() as f:
    rows = {int(r["dimension"]): r for r in csv.DictReader(f)}
dens = {n: Q(r["center_squared"]) for n, r in rows.items()}
gain = Q(101, 100)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def det(a):
    if not a:
        return 1
    return sum((-1)**j * v * det([row[:j] + row[j+1:] for row in a[1:]])
               for j, v in enumerate(a[0]) if v)


def form(x, m):
    return sum(u*v*a for u, row in zip(x, m) for v, a in zip(x, row))


def gain_pct(r):
    return (sqrt(r)-1)*100


# Twice ordinary quaternion coordinates. The operators in the certificate
# act on rows, so multiplication by a unit is on the right.
def times(p, q):
    a, b, c, d = p
    x, y, z, w = q
    v = [a*x-b*y-c*z-d*w, a*y+b*x+c*w-d*z,
         a*z-b*w+c*x+d*y, a*w+b*z-c*y+d*x]
    require(all(t % 2 == 0 for t in v), "quaternion parity")
    return tuple(t//2 for t in v)


def p48():
    normal = [[2, 1, 0, 0], [1, 2, 1, 1], [0, 1, 2, 0], [0, 1, 0, 2]]
    scale = Q(39, 40)
    shells = {j: set() for j in (1, 2, 3)}
    # Doubled coordinates have a common parity. Norm <= 3 implies |q_i| <= 3.
    for q in product(range(-3, 4), repeat=4):
        if len({x % 2 for x in q}) > 1:
            continue
        a, b, c, d = q
        z = [(a-d)//2, d, (b-d)//2, (c-d)//2]
        norm = sum(x*x for x in q)//4
        require(form(z, normal) == 2*norm, "Hurwitz form")
        if norm in shells:
            shells[norm].add(q)
    require([len(s) for s in shells.values()] == [24, 24, 96], "shells")
    for j, shell in shells.items():
        left = shell.copy()
        reps = []
        while left:
            q = max(left)
            orbit = {times(q, u) for u in shells[1]}
            require(len(orbit) == 24 and orbit <= left, "orbit")
            left -= orbit
            reps.append(q)
        print("P48n, norm", j, "depth >=", 6-2*j*scale, "doubled representatives", reps)
    for k in range(1, 5):
        d = det([r[:k] for r in normal[:k]])
        require(Q(3, 2)**(48+k)/d == dens[48+k], "P48 baseline")
        require(scale**(-k) > gain**2, "one percent")
        print(48+k, "target depth >", round(6-2/float(gain)**(2/k), 10),
              "gain at 4.05", round(gain_pct(scale**(-k)), 6))


def mw80():
    h = Q(json.loads((RESEARCH / "mw80_tilt_20261212/results.json").read_text())["vertical_squared"])
    for k, det_factor in enumerate((1, Q(3, 4), Q(1, 2), Q(1, 4), Q(1, 8)), 1):
        n = k+80
        limit = Q(7, 2)**n / 41**12 / dens[n]
        ratio = limit / (det_factor*h**k)
        if k <= 2:
            require(ratio == 1, "MW80 baseline")
        print(n, "det <", round(float(limit/gain**2), 10),
              "uniform depth >", round(14-float(limit/det_factor/gain**2)**(1/k), 10),
              "gain at same depth", round(gain_pct(ratio), 6))
    # Edges 01,02,03,12,13 of squared length h, edge 23 of squared length 4.
    for last in (h, Q(4)):
        m = [[h, h/2, h/2], [h/2, h, h-last/2], [h/2, h-last/2, h]]
        r = Q(7, 2)**83 / 41**12 / det(m) / dens[83]
        require(r > gain**2 and det(m) > 0, "tetrahedron gain")
        # z_i^2 <= m^{-1}_{ii} m[z]. Prove the box covers every short vector.
        for i in range(3):
            minor = [row[:i]+row[i+1:] for j, row in enumerate(m) if i != j]
            require(14*det(minor) < 9*det(m), "search box")
        gaps = {}
        for z in product(range(-2, 3), repeat=3):
            t = form(z, m)
            if 0 < t < 14:
                gaps[t] = gaps.get(t, 0) + 1
        print("83D, det", round(float(det(m)), 9), "gain", round(gain_pct(r), 6),
              "required depths with multiplicities", [(round(float(14-t), 7), gaps[t]) for t in sorted(gaps)])
        require(form((-1, 1, 1), m) == 3*h-last < 14, "coplanar failure")
    # Only a finite starting pattern, no assertion about depths of real lifts.
    p = (4, 0)
    s = set()
    a, b = p
    while (a, b) not in s:
        s.add((a, b))
        a, b = (25*a+19*b) % 41, (25*a+25*b) % 41

    def link(x, y):
        return tuple((i-j) % 41 for i, j in zip(x, y)) in s

    shared = [x for x in sorted(s) if link(x, p)]
    edges = [(x, y) for x, y in combinations(shared, 2) if link(x, y)]
    require((len(s), len(shared), len(edges)) == (48, 8, 10), "starting patterns")
    print("Pairs completing the fixed edge in the mod-41 model", edges)


def mw92():
    for k in range(2, 7):
        # A balanced integer Gram on k+1 vectors with zero sum. No embedding assumed.
        n = 92-k
        a, r = divmod(182, k)
        c = [[182 if i == j else -a for j in range(k+1)] for i in range(k+1)]
        for i in range(k+1):
            for d in range(1, r//2+1):
                c[i][(i+d) % (k+1)] -= 1
                c[i][(i-d) % (k+1)] -= 1
            if r % 2:
                c[i][(i+(k+1)//2) % (k+1)] -= 1
        require(not any(map(sum, c)) and list(map(list, zip(*c))) == c, "normal Gram")
        h = [row[:k] for row in c[:k]]
        d = det(h)
        # 47 times the cofactor matrix, divided by det(h).
        v = [[Q(47*(-1)**(i+j)*det([row[:i]+row[i+1:] for l, row in enumerate(h) if l != j]), d)
              for i in range(k)] for j in range(k)]
        labels = [[int(i == j) for j in range(k)] for i in range(k+1)]
        b = max(form([u-w for u, w in zip(x, y)], v) for x, y in combinations(labels, 2))
        r2 = (k+1)**2*((16-b)/4)**n/47**(14-k)/d/dens[n]
        print(n, "formal det", d, "beta", b, "gain", round(gain_pct(r2), 6))
    for k in range(1, 5):
        require(dens[92+k] == dens[92]*Q(4**k, [4, 12, 32, 64][k-1]), "MW92 baseline")
        require(Q(13, 16)**(92+k)*4**k < 1, "lower endpoint")


def other():
    require(set(rows) == set(range(1, 97)), "catalog")
    require(dens[33] == Q(16, 3) and dens[35] == Q(64, 3), "E7 densities")
    unit = Q(2**39, 12*2**52)/dens[39]
    require(5813**2*unit < gain**2 < 5814**2*unit, "39 threshold")
    require(Q(552*4, 729*3) < gain < Q(553*4, 729*3), "78 threshold")
    for n, m, cov2 in [(23, 4, 1), (47, 6, 1), (71, 8, 1), (79, 14, 41**12), (91, 16, 47**14)]:
        beta = Q(m, n+1)
        ratio = 4*beta*((m-beta)/4)**n/cov2/dens[n]
        print(n, "ceiling gain, two consecutive labels", round(gain_pct(ratio), 9))
    for n, m, cov2 in [(46, 6, 1), (90, 16, 47**14)]:
        beta = Q(2*m, n+2)
        ratio = Q(27, 4)*beta**2*((m-beta)/4)**n/cov2/dens[n]
        print(n, "ceiling gain, three independent labels", round(gain_pct(ratio), 9))


if __name__ == "__main__":
    p48()
    mw80()
    mw92()
    other()
