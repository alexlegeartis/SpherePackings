from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from math import comb, factorial
from functools import reduce

def exterior(n,Q,R2,m):
 L=Q-R2
 d=[Q-F(2*j,j+1) for j in range(n)]
 assert 0<L<=d[-1]
 i=[1/x for x in d]
 b=[i[0]]+[i[j]-i[j-1] for j in range(1,n)]
 assert all(t>0 for t in b)
 C=[F(1)]+[F(0)]*m
 for j in range(n-1,0,-1):
  P=[b[j]**k for k in range(m+1)]
  C=[sum(comb(k,l)*P[k-l]*C[l] for l in range(k+1))/(2*k+n-j) for k in range(m+1)]
 E=[factorial(n-1)*sum(comb(k,l)*b[0]**(k-l)*C[l] for l in range(k+1)) for k in range(m+1)]
 cat=[1]
 for k in range(1,m+1): cat.append(sum(cat[i]*cat[k-1-i] for i in range(k)))
 g=[1]+[0]*m
 for _ in range(n):g=[sum(cat[i]*g[k-i] for i in range(k+1)) for k in range(m+1)]
 assert E[0]==1
 assert all(g[k]==F(n,2*k+n)*comb(2*k+n,k) for k in range(m+1))
 return (L/2)**n * sum(g[k]*(L/4)**k*E[k] for k in range(m+1)) / reduce(lambda a,b:a*b,d,F(1))
p=exterior(4,F(8,5),F(3,2),45)
q=exterior(4,F(817,500),F(3,2),45)
f=p+F(43,243)*(q-p)
Li=F("0.628071145232134")
target=F("0.6278220686657682")
U=Li*(1-f)
with localcontext() as ctx:
 ctx.prec=52
 out=lambda z:D(z.numerator)/D(z.denominator)
 print("ordinary",out(p),"long",out(q),"mixture",out(f),"upper",out(U),"beat",U<target)
assert q>p>0
CEILING=F("0.627821923471")
assert U<CEILING<target
print("outward decimal ceiling", "0.627821923471")
print("PASS — exact arithmetic; pinned crop and long-flag volume share are explicit inputs")

# Five-dimensional common hinge excess E, not independent radii.
E=F(6,5)
B4=(12-E)/(8-E)
B5=4*(8-E)/(20-3*E)
assert B4==F(27,17)<F(8,5) and B5==F(68,41)<F(5,3)
# With hinge excess e, 2c−b−17/10 >= e(7−4e)/(50(8−e)) >= 0.
assert 7-4*E>0 and 8-E>0
xmax=(B5-F(3,2))/(F(17,10)-F(3,2))
s=F("0.405")
assert xmax==F(65,82) and F(1,2)<xmax<1
assert s*s < xmax*(1-xmax)
weight=s/(2+s)
assert weight==F(81,481)
p5=exterior(5,F(17,10),F(169,100),45)
U5=F("0.504437299023206166")*(1-weight*p5)
B5out=F("0.504437298991825")
assert U5<B5out<F("0.5044372989922310")
with localcontext() as ctx:
 ctx.prec=52
 print("5D long flag exterior",out(p5),"upper",out(U5))
 print("5D outward decimal ceiling", "0.504437298991825")
print("PASS — combined 4D and 5D exact transfer endpoints")
