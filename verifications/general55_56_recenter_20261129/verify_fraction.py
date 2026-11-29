from fractions import Fraction as F
from math import factorial as fact
import sys,json,hashlib
sys.set_int_max_str_digits(0)
d=json.load(sys.stdin)
def poch(x,n):
 p=F(1)
 for i in range(n):p*=x+i
 return p
Q=[F(1)]
for f in d["Q_factors"]:
 t=f["type"]
 if t=="negative_linear":a=F(f["a"]);p=[F(1), 1/a]
 elif t=="positive_double":a=F(f["mid"]);p=[F(1), -2/a, 1/a**2]
 elif t=="complex_pair":
  a,b=map(F,[f["re"],f["im"]]);c=a*a+b*b;p=[F(1),-2*a/c,1/c]
 else:raise ValueError(t)
 out=[F(0)]*(len(Q)+len(p)-1)
 for i,x in enumerate(Q):
  for j,y in enumerate(p):out[i+j]+=x*y
 Q=out
assert hashlib.sha256(("".join(str(x)+"\n" for x in Q)).encode()).hexdigest()==d["canonical_Q_coefficient_lines_sha256"]
def moment(a):return sum(q*poch(a,i) for i,q in enumerate(Q))
P0=moment(F(57,2)); assert P0==F(d['P0_exact'])
K=d['kernel'];E=F(d['E_exact']);z0,z1=map(F,K['z'])
lam=F(55,2)
for n,U in [(55,F("3.63329064e-8")),(56,F("2.36711274e-8"))]:
 a=b=c=F(0)
 for l,(w,B) in enumerate(zip(K['co'],K['B'])):
  if l%2:continue
  avg=sum((-1)**i*poch(lam,l-i)*2**(l-2*i)*poch(F(1,2),(l-2*i)//2)/(fact(i)*fact(l-2*i)*poch(F(n,2),(l-2*i)//2)) for i in range(l//2+1))
  h=F(w)*avg*fact(l)/poch(2*lam,l)
  a+=h*F(B[0][0]);b+=h*F(B[0][1]);c+=h*F(B[1][1])
 det=a*c-b*b;assert a>0 and det>0
 s=(c*z0*z0-2*b*z0*z1+a*z1*z1)/det
 A=moment(F(57-n,2));assert A>0
 X=(P0+s+E)/A
 if n==55:
  # pi > 31415926535897/10^13, weaker than the simple Machin bound.
  lo_pi=F(31415926535897,10**13)
  alt=lambda K,x:sum(((-1)**j * F(1,(2*j+1)*x**(2*j+1))) for j in range(K))
  assert 16*alt(12,5)-4*alt(5,239)>lo_pi
  ga=F(fact(56),4**28*fact(28))
  assert X*X*F(25,4)**55 < U*U*ga*ga*lo_pi
 else:assert X*F(25,4)**28/fact(28)<U
 print(n,'strict upper verified',float(U),'A',float(A),'s',float(s),'Numerator',float(P0+s+E))

