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
d=6
Q=F(26,15); R2=F(167,100); E=49*Q-84
assert E==F(14,15)
b=4*(8-E)/(20-3*E); c=(20-3*E)/(2*(6-E))
assert b==F(212,129)<F(5,3) and c==F(129,76)<F(12,7)
assert E*F(11,10)/(10*(2-E/2))<F(1,5)
assert F(45,100)**2>F(1,5) and F(11,100)**2>F(6,500)
P=(F(45,100)*E)**2/(2-E/2)
lo=F(12,5)-E/25-P
hi=F(2,5)+ E/10+P
assert 0<lo and hi<F(3,10)*lo and (1+4*F(3,10))**2<5
assert F(8,5)+2*(2-F(8,5))**2/(4-F(8,5))==Q
assert 4-4*F(2,5)-F(2,5)**2>0
assert 28-15*E>0 and 20-3*E>0
xmax=(c-F(8,5))/(Q-F(8,5))
gamma=F("0.443")
assert xmax==F(111,152) and F(1,2)<xmax<1
assert gamma**2<xmax*(1-xmax)
p=exterior(6,F(12,7),R2,45)
q=exterior(6,Q,R2,45)
assert 0<p<q
weight=gamma/(2+gamma)
assert weight==F(443,2443)
f=p+weight*(q-p)
U=F("0.400340550250618")*(1-f)
with localcontext() as ctx:
 ctx.prec=52
 out=lambda z:D(z.numerator)/D(z.denominator)
 print("ordinary",out(p),"long",out(q),"mixture",out(f),"upper",out(U))
assert U < F("0.400340361025") < F("0.400340437136745")
print("PASS — exact hinge and exterior arithmetic")
