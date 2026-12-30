"""Bounds for the minimum-minus-diameter guarantee for simplex sections."""
import csv
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORDS = HERE.parents[1] / 'records'
GOAL = Q(101, 100)**2


def table(name):
    with (RECORDS / name).open() as f:
        return {int(r['dimension']): Q(r['center_squared']) for r in csv.DictReader(f)}


lat = table('lattice-lower.csv')
general = table('chronology.csv')
assert sorted(lat) == sorted(general) == list(range(1,97))


def ratio(N, k):
    return lat[N]/general[N-k] * (k+1)**3 * Q(2*k, N)**k * Q(N-k, N)**(N-k)


def cap(N, k, m, p=1, j=1):
    n, l = N-k, k-j
    u = Q(l, n+l)
    return (lat[N]/general[n]/GOAL * (k+1)**2 * (l+1)
            * (2*u)**l * Q(4*p,m)**j * (1-u)**n)


def screen():
    with (HERE/'screen.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['parent', 'target', 'codimension', 'ceiling_ratio_approx', 'above_1pct'])
        counts = [0]*96
        for N in range(2,97):
            for k in range(1,N):
                r = ratio(N,k)
                counts[k] += int(r > GOAL)
                w.writerow([N,N-k,k,format(sqrt(r),'.10g'),int(r>GOAL)])
    print('All pairs', 4560, 'excluded by volume',4560-sum(counts))
    print('k=1..4', sum(96-k for k in range(1,5)), 'surviving counts', *counts[1:5])
    print('89D norm limit',float(cap(92,3,16,47)))
    print('88D pair determinant limit',float(cap(92,4,16,47,2)))


def det(h):
    if len(h) == 1:
        return h[0][0]
    return sum((-1)**i * a * det([row[:i]+row[i+1:] for row in h[1:]])
               for i, a in enumerate(h[0]) if a)


def loss(h, p):
    k = len(h)
    for t in range(1,k+1):
        d = det([r[:t] for r in h[:t]])
        if d <= 0:
            return None
    c = [[(-1)**(i+j)*det([r[:j]+r[j+1:] for u,r in enumerate(h) if u != i])
          for j in range(k)] for i in range(k)]
    b = max([c[i][i] for i in range(k)] +
            [c[i][i]+c[j][j]-2*c[i][j] for i in range(k) for j in range(i)])
    return d, Q(p*b,d)


def formal(N, k, m, sub=False):
    # For sub=True take the orthogonal section of a unimodular parent of
    # dimension N+1 by one minimal vector, and scale dual products by m.
    p = m if sub else 1
    assert lat[N] == Q(m,4)**N / p
    # For these small parents we can even set the target equal to the record.
    assert 2 <= k <= 4 and ratio(N,k) < 4
    limit = cap(N,k,m,p)*GOAL
    pair_limit = limit*Q(2*(k-1),k)
    options = []
    for c in range(-m//2+1,m//2+1) if sub else (0,):
        for r in range(m, ceil((limit+c*c)/p), 2):
            if p*r-c*c < limit:
                options.append((p*r-c*c, c))
    options.sort()
    full, best, witness = 0, Q(0), None
    for data in combinations_with_replacement(options,k+1):
        norms, residues = zip(*data)
        if sub and sum(residues)%m:
            continue
        def legal(i,j,v):
            if (v+residues[i]*residues[j]) % p:
                return False
            for sign in (-1,1):
                c = (residues[i]+sign*residues[j]+m//2)%m-m//2 if sub else 0
                t = norms[i]+norms[j]+sign*2*v
                if t+c*c < m*p or (sign == 1 and t >= pair_limit):
                    return False
            return True
        pairs = list(combinations(range(k),2))
        ranges = {e: set(v for v in range(-max(norms),max(norms)+1) if legal(*e,v))
                  for e in combinations(range(k+1),2)}
        # The last norm fixes the sum of all off-diagonal entries.
        rem = norms[k]-sum(norms[:k])
        if rem%2:
            continue
        for values in product(*(sorted(ranges[e]) for e in pairs[:-1])):
            last = rem//2 - sum(values)
            if last not in ranges[pairs[-1]]:
                continue
            h = [[0]*k for _ in range(k)]
            for i in range(k):
                h[i][i] = norms[i]
            for (i,j),v in zip(pairs,values+(last,)):
                h[i][j] = h[j][i] = v
            if any(-sum(h[i]) not in ranges[i,k] for i in range(k)):
                continue
            result = loss(h,p)
            if result is None:
                continue
            full += 1
            d,b = result
            if b >= m:
                continue
            value = (lat[N]/general[N-k]*(k+1)**2 * Q(4*p,m)**k / d * (1-b/m)**(N-k))
            if value > best:
                best = value
                witness = (h,d,b)
    print(N,'->',N-k, 'cap',round(float(limit),5), 'options',options, 'matrices',full,
          'best ratio',round(sqrt(best),9), 'best',witness,flush=True)
    return best


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    screen()
    # For 9D the dual bound forces all normals to be vertical. For the
    # 46D section by scaled A2 the dual minimum is at least 6-2.
    assert lat[9] == Q(1,2)**9 and cap(9,4,2) < 2
    assert lat[46] == Q(3,2)**46 / 27 and cap(46,4,6)*GOAL < 4
    # In the standard Lambda9 model, at threshold 1 an additional normal
    # could only have squared norm 2 and zero vertical coordinate.
    assert 2 < cap(9,4,2)*GOAL < Q(9,4)
    assert Q(3,2)*cap(9,4,2)*GOAL < 4
    for N,m,p,step in [(72,8,1,2),(80,14,41,1)]:
        # Positive scaled dual norms are multiples of step.
        values = [(lat[N]/general[N-1] * Q(16*p,m*w) * (1-Q(p,m*w))**(N-1), w)
                  for w in range(step, ceil(cap(N,1,m,p)*GOAL), step) if m*w > p]
        best,w = max(values)
        print(N,'->',N-1, 'best one-normal squared ratio',best,'at',w)
        assert best == 1
    residual = {(N,N-k) for N in range(2,97) for k in range(1,min(5,N))
                if N-k >= 5 and ratio(N,k) > GOAL}
    assert {(9,5),(46,42)} <= residual
    residual -= {(9,5),(46,42)}
    for N,m in [(8,2),(24,4),(48,6),(72,8)]:
        for n in range(max(5,N-5),N):
            for t in (N,N-1):
                if 2 <= t-n <= 4 and ratio(t,t-n) > 1:
                    best = formal(t,t-n,m,t<N)
                    assert best <= 1
                    residual.discard((t,n))
    print('Remaining k<=4, n>=5',sorted(residual))
    assert residual == {(90,86),(91,87),(92,88),(92,89)}
