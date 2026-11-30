#!/usr/bin/env python3
"""Exact finite arithmetic supporting the five-dimensional D5-root-star result."""
from fractions import Fraction as F
from itertools import combinations, product

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def d2(x,y):return sum((a-b)**2 for a,b in zip(x,y))
def e(i):return tuple(int(j==i) for j in range(5))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sc(x,s):return tuple(a*s for a in x)
def rr(i,j,a,b):return add(sc(e(i),a),sc(e(j),b))
D=[rr(i,j,a,b) for i,j in combinations(range(5),2)
               for a,b in product((-1,1),repeat=2)]
C=list(product((-1,1),repeat=5))
P=[sc(r,4) for r in C]  # rational configuration in units 1/5
X=[(0,)*5]+[sc(r,5) for r in D]+P
assert len(set(X))==73 and min(d2(x,y) for x,y in combinations(X,2))==50
assert all(sum(d2(p,sc(r,5))==50 for r in D)==10 for p in P)
assert all(min(d2(sc(r,5),p) for p in P)==50 for r in D)
assert min(d2(x,y) for x,y in combinations(P,2))==64
cap_cube=F(1,3840)
cap_axis=F(1,11520)
defect=32*(cap_cube+5*cap_axis)
assert defect==F(1,45) and 2-defect==F(89,45)
assert (2-defect)/2==F(89,90)

r=rr(0,1,1,1);p=(F(4,5),)*5
inherited=[sc(r,-1)]+[add(y,sc(r,-1)) for y in D if dot(y,r)==1]
assert len(inherited)==13 and all(dot(y,y)==2 for y in inherited)
frame=[[sum(y[i]*y[j] for y in inherited) for j in range(5)] for i in range(5)]
assert frame==[[7,1,0,0,0],[1,7,0,0,0],[0,0,4,0,0],[0,0,0,4,0],[0,0,0,0,4]]
assert d2(p,add(r,rr(2,3,1,1)))==F(4,5)

A=[rr(i,j,1,1) for i,j in combinations(range(5),2)]
P0=[add(x,sc(p,-1)) for x in A]
assert all(dot(y,y)==2 for y in P0)
assert all(dot(P0[i],P0[j])==dot(A[i],A[j]) for i,j in combinations(range(10),2))
assert [[sum(y[i]*y[j] for y in A) for j in range(5)] for i in range(5)] \
       ==[[1+3*(i==j) for j in range(5)] for i in range(5)]
q=add(p,sc(e(1),-F(8,5)))
assert d2(q,add(p,rr(0,1,1,-1)))==F(34,25)
assert F(1,16)*3<F(1,2)
assert 1+3*F(1,16)+F(1,512)<F(5,4) and F(5,4)**2<F(8,5)
assert F(4,5)<F(9,10)**2 and (F(9,10)+F(4,16))**2<2
assert F(34,25)<F(7,6)**2 and F(20,3)<F(8,3)**2
assert F(67,48)**2<2
assert F(4,5)>F(1,4)**2 and F(34,25)>F(11,48)**2

# Any 4-support omission outside the largest coordinate yields an exact
# collision. Top four give a strong collision, used with eight near guards.
assert (F(11,8)*F(8,5))-F(19,9)==F(4,45)
assert 4-4*(F(8,5)-1)/(F(5,8)*F(8,5)+F(1,9))==F(46,25)
assert F(46,25)<F(679,500)**2 and F(13,2)<F(13,5)**2
assert (F(679,500)+F(18,5)*F(3,200))**2<2
assert F(5,2)<F(8,5)**2 and F(144,25)<6
assert 2-F(400,3)*(6*F(1,100))**4==F(1998272,1000000)
assert 2-20*(6*F(3,200))**4==F(19986878,10000000)

# A cutter at controlled pole sum intersects only O(epsilon^4) strips.
assert 32*5*F(1,3)+32*5*4*F(1,8)==F(400,3)
assert 80*2*(F(1,24)+4*F(1,48))==20

# Exact other-site radius >=2 with all 32 plugs present.
span=[]
for j in (1,2,3):
    for k in (4,5):
        c=1 if j==1 else 2
        left=[]
        for S in (F(2),F(4)):
            a=S/2;b=(5*S+6)/8
            K=c*k-2*j
            x=(a*k-2*b)/K;y=(c*b-j*a)/K
            assert x>=0 and y>=0
            val=j*(x+y)**2+(k-j)*y*y
            assert val<S
            left.append(val)
        span.append(left)
assert span==[[F(1),F(49,16)],[F(8,9),F(461,144)],
              [F(1),F(89,32)],[F(5,6),F(121,48)],
              [F(1),F(49,16)],[F(7,8),F(97,32)]]
assert all(F(2)*j<16 and F(4)*j<16 for j in (2,3))
for k in (4,5):
    assert all(((5*S+6)/8)**2/k<S for S in (F(2),F(4)))

# Minimum eight supports for the uniform six strong-mask rule.
labels=[]
for omit in range(5):
    for b in product((-1,1),repeat=4):
        val=list(b);val.insert(omit,0);labels.append(val)
masks=[0]*40
neighbors=[]
for t,S in enumerate(labels):
    saved=[]
    for r,x in enumerate(D):
        if all(x[i]==0 or x[i]==S[i] for i in range(5)):
            masks[r]|=1<<t;saved.append(r)
    assert len(saved)==6
    neighbors.append(saved)
assert all(x.bit_count()==12 for x in masks)
covered=0
for j,t in enumerate(D):
    if tuple(i for i,c in enumerate(t) if c) in {(0,1),(2,3)}:
        covered|=masks[j]
all_mask=(1<<80)-1
assert covered==all_mask
memo=[set() for _ in range(8)]
def cover(C,n):
    if C==all_mask:return True
    missed=all_mask^C
    if missed.bit_count()>12*(7-n) or C in memo[n]:return False
    memo[n].add(C)
    t=(missed&-missed).bit_length()-1
    return any(cover(C|masks[j],n+1) for j in neighbors[t])
assert not cover(0,0)
assert (2-F(89,45))/4==F(1,180)
print("Fixed-star volume, physical shell, blockers, isolated anchors and 8 guards PASS.")
