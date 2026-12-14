"""Exact rational replay of the six-dimensional full flag exterior bound."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import reduce
from itertools import accumulate
from math import comb, factorial
from collections import defaultdict

degree = 45
A = Q(12, 7)
R2 = Q(167, 100)
L = A - R2
D = [A - Q(2*j, j+1) for j in range(6)]
B = Q("0.400340550250618")  # outward pointwise crop constant, Li
CEILING = Q("0.400340437136745")
HASHIMOTO_DISPLAY = Q("0.4003404371814636")
assert Q(0) < L < min(D)
assert all(D[j] > D[j+1] for j in range(5))
b = [1/D[0]] + [1/D[j]-1/D[j-1] for j in range(1,6)]
assert all(x>0 for x in b)

# Moment recurrence: integration over 0 <= t5 <= ... <= tj <= 1.
C = [Q(1)] + [Q(0)]*degree
for j in range(5, 0, -1):
    P = [b[j]**i for i in range(degree+1)]
    C = [sum(comb(k,m)*P[k-m]*C[m] for m in range(k+1))/(2*k+6-j)
         for k in range(degree+1)]
E = [factorial(5)*sum(comb(k,m)*b[0]**(k-m)*C[m] for m in range(k+1))
     for k in range(degree+1)]
assert E[0] == 1

# Independent direct Dirichlet integration through order 5.
K = defaultdict(Q)
for i in range(6):
    for j in range(6):
        exponent = [0]*6
        exponent[i] += 1
        exponent[j] += 1
        K[tuple(exponent)] += 1/max(D[i],D[j])
P = {(0,)*6: Q(1)}
for k in range(1,6):
    H = defaultdict(Q)
    for a,v in P.items():
        for h,z in K.items():
            H[tuple(i+j for i,j in zip(a,h))] += v*z
    P = H
    ek = sum(v*reduce(lambda x,y:x*factorial(y),a,Q(factorial(5)))/factorial(5+2*k)
             for a,v in P.items())
    assert ek == E[k]

# Catalan recursion and independent convolution of the six identical series.
catalan = [1]
for n in range(1,degree+1):
    catalan.append(sum(catalan[i]*catalan[n-1-i] for i in range(n)))
coef = [1]+[0]*degree
for j in range(6):
    coef = [sum(coef[k]*catalan[n-k] for k in range(n+1)) for n in range(degree+1)]
assert all(Q(coef[k]) == Q(6,2*k+6)*comb(2*k+6,k) for k in range(degree+1))

norm = (L/2)**6/reduce(lambda a,b:a*b,D,Q(1))
partial = list(accumulate(norm*coef[k]*(L/4)**k*E[k] for k in range(degree+1)))
f = partial[-1]
bound = B*(1-f)
assert 0 < f < 1 and bound < CEILING < HASHIMOTO_DISPLAY
assert HASHIMOTO_DISPLAY-CEILING > Q("0.000000000044")
assert B*(1-partial[6]) < HASHIMOTO_DISPLAY
with localcontext() as ctx:
    ctx.prec = 62
    out = lambda x: Decimal(x.numerator)/Decimal(x.denominator)
    print("exterior lower bound", out(f))
    print("density upper bound", out(bound))
    print("outward decimal ceiling", out(CEILING))
    print("gap against published decimal", out(HASHIMOTO_DISPLAY-CEILING))
    print("PASS — exact arithmetic; Li pointwise crop is an explicit input")
