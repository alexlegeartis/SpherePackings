import sympy as s
from pathlib import Path
from math import isqrt
v=iter(map(int,Path("input.txt").read_text().split()))
n=28; S=2**32
out=[]
for _ in range(2):
 D=[(next(v)+128)//256 for i in range(n)]
 U=[[ (next(v)+128)//256 for j in range(n)] for i in range(n)]
 G=s.Matrix(n,n,[next(v) for i in range(n*n)])
 oth=[next(v) for i in range(n)]
 f=[next(v) for i in range(n)]
 assert G==G.T and all(G[i,i]%2==0 for i in range(n))
 assert all(d>0 for d in D) and all(U[i][j]==0 for i in range(n) for j in range(i+1))
 W=s.Matrix(U)+S*s.eye(n)
 E=W.T*s.diag(*D)*W-S**3*G
 assert all(G[:i,:i].det(method="domain-ge")>0 for i in range(1,n+1))
 I=G.inv()
 K=[isqrt(int(24*I[i,i])) for i in range(n)]
 assert max(K)<=32
 err=sum(abs(E[i,j])*K[i]*K[j] for i in range(n) for j in range(n))
 assert err < S**3//1024,(err,S**3)
 lim=[sum(abs(W[i,j])*32 for j in range(n)) for i in range(n)]
 assert max(lim)<2**50 and sum(D[i]*lim[i]**2 for i in range(n))<2**125
 print("cert",K,"approx error",float(err/S**3))
 out.extend(D);out.extend(x for row in U for x in row);out.extend(K);out.extend(G);out.extend(oth);out.extend(f)
assert next(v,None)==None
Path("audit_input.txt").write_text(' '.join(map(str,out))+"\n")
