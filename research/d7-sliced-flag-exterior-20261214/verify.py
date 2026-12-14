from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from math import isqrt,prod
Q=F(12,7); R2=F(8,5); G=F(7,4)-Q
A=F("0.318741391960"); target=F("0.3186119621983869")
D0=[Q-F(2*j,j+1) for j in range(6)]
M=10**10
def ceil_sqrt_q(q):
  n=isqrt((q.numerator*M*M)//q.denominator)
  assert F(n*n,M*M)<=q
  return F(n+1,M)
def v(s,b):
  delta=Q-ceil_sqrt_q(Q*(R2-G*s*s))
  assert 0<delta<Q and (Q-delta)**2>Q*(R2-G*s*s)
  nodes=[F(0)]+[delta/d for d in D0]
  tail=sum((x-b)**6/prod(x-y for y in nodes if y!=x) for x in nodes if x>b)
  # Independent divided-difference table (no product denominator).
  q=sorted(nodes)
  table=[max(F(0),x-b)**6 for x in q]
  for k in range(1,len(q)):
    table=[(table[j+1]-table[j])/(q[j+k]-q[j]) for j in range(len(table)-1)]
  assert table==[tail]
  assert 0<=tail<=1
  return delta**6*(1-tail)/prod(D0)
def calculate(n):
  # m=7 coordinates: choosing λ7 leaves 6 coordinates; normalize by 7!.
  f=sum(v(F(i,n),1-F(i+1,n)) for i in range(n))*7/n
  return f, A*(1-f)
CUT=F("0.318601781967")
f,u=calculate(2048)
with localcontext() as ctx:
 ctx.prec=55
 print("exterior lower bound",D(f.numerator)/D(f.denominator))
 print("density upper bound",D(u.numerator)/D(u.denominator))
 assert u<CUT<target
 print("outward decimal ceiling",CUT)
 print("PASS — exact arithmetic; Li pointwise crop is an explicit input")
