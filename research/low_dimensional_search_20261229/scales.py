"""Unequal block sizes in dimensions 9 and 10. Only integer and rational tests."""
import json
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from sixth import H, F, check, cache, COS, DEPTH, sym

WEIGHTS = json.loads(Path(__file__).with_name("scale_weights.json").read_text())
UNIT = 10**7


@cache
def upper(sq, exponent):
    # Round (sqrt(sq))^exponent up in units 10^-7, by integer comparisons.
    a,b = exponent.numerator,2*exponent.denominator
    target = sq.numerator**a * UNIT**b
    lo,hi = 0,4*UNIT
    check(hi**b * sq.denominator**a >= target)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b * sq.denominator**a >= target:
            hi = mid
        else:
            lo = mid
    return hi


def corners(n, left, right):
    if n < 20 and n != 16:
        for x in (left,right):
            for i in range(1,5):
                yield (2*x,)+((1-x)/i,)*i+(F(0),)*(4-i)
        return
    # In the simplex of sorted block logs, cut on the largest plane.
    nine = n < 20
    vertices = [(F(0),)*int(nine)+(F(1,i),)*i+(F(0),)*(5-int(nine)-i)
                for i in range(1,6-int(nine))]
    if nine:
        vertices.append((F(2),)+(F(0),)*4)
    j = int(nine)
    for x in vertices:
        if left <= x[j] <= right:
            yield x
    for x,y in combinations(vertices,2):
        for t in (left,right):
            if x[j] > t > y[j]:
                f = (t-y[j])/(x[j]-y[j])
                yield tuple(f*a+(1-f)*b for a,b in zip(x,y))


@cache
def profile(row, shell, nine, singled):
    x = F(1)
    if nine:
        x = F(COS[row[0]*shell[0] % 6],2)
        row,shell = row[1:],shell[1:]
    if singled:
        x *= H[row[0]][shell[0]]
        row,shell = row[1:],shell[1:]
    return x*sym(row,shell)


def interval(n, lo, hi, weights):
    nine = n < 20
    singled = n == 16 or not nine
    ratio_sq = F(n*n,162) if nine else F(16*n*n,25*243)
    vertices = [tuple(upper(ratio_sq,x) for x in v)
                for v in corners(n,F(lo,120),F(hi,120))]
    prefix = ([range(4)] if nine else []) + ([range(7)] if singled else [])
    cutoff = len(prefix)
    rows = [(tuple(map(int,t)),w) for t,w in weights.items()]
    check(all(type(w) is int and w >= 0 and len(r) == 5 for r,w in rows))
    worst = None
    for start in product(*prefix):
        for rest in combinations_with_replacement(range(7),5-cutoff):
            s = start+rest
            depth = [DEPTH[i] for i in s]
            if nine:
                depth[0] = 2*s[0]**2
            depth[cutoff:] = sorted(depth[cutoff:],reverse=True)
            # Strict improvement leaves some volume slack. A simultaneous
            # expansion to the budget makes every allowed distance strict.
            if max(sum(a*b for a,b in zip(depth,v)) for v in vertices) <= 72*UNIT:
                continue
            t = sum(w*profile(r,s,nine,singled) for r,w in rows)
            worst = t if worst is None else max(worst,t)
    check(worst is not None and worst < 0)
    cap = 1+sum(weights.values())/(-worst)
    check(cap < n)
    return cap


def run():
    # The smaller nontrivial budgets force the unscaled grid minimum.
    check(F(13**2,162) < F(20,18) and F(13**2,162) < F(26,24)**2)
    check(F(16*21**2,25*243) < F(26,24)**2)
    for n in [*range(14,19),*range(22,31)]:
        start = 0 if n < 20 else 24
        bounds = []
        for lo,hi,weights in WEIGHTS[str(n)]:
            check(lo == start and lo < hi <= 120)
            bounds.append(interval(n,lo,hi,weights))
            start = hi
        check(start == 120)
        print("PASS",n,"centers,",len(bounds),"intervals, maximum cap",
              round(float(max(bounds)),6))


if __name__ == "__main__":
    run()
