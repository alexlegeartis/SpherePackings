#!/usr/bin/env python3
"""Exact 4D 24-core radial/degree-four ledger. Optional arg: original energy package directory."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import hashlib
import json
import sys
import runpy

def pmul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def sb(a):
    f=10**18
    s=isqrt((a.numerator*f*f)//a.denominator)
    return Q(s,f),Q(s+1,f)

def atanz(z):
    x=sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(20))
    return x,x+z**41/41

assert __debug__ and len(sys.argv) in (1,2)
here = Path(__file__).resolve().parent
parent = here.parent/"hybrid_volume_energy20261130"
original = (Path(sys.argv[1]).resolve() if len(sys.argv)==2
            else here.parent/"refinement_energy20261115")
argv = sys.argv
try:
    sys.argv = [str(parent/"verify.py"), str(original)]
    upstream = runpy.run_path(str(parent/"verify.py"))
finally:
    sys.argv = argv
a=[Q(4712851431,125000000000000000),
   Q(1134526860477,1000000000000000000),
   Q(896042061,25000000000000000),
   Q(951046078923,1000000000000000000)]
raw=(original/'polynomials.json').read_bytes()
assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest() \
    == "6090c55b2acef0805ed57fd38d08f10f697a1b90"
assert list(map(Q,json.loads(raw)["1"]["coefficients"][1:5]))==a
assert all(x>0 for x in a)
l5,u5=atanz(Q(1,5))
l239,u239=atanz(Q(1,239))
pilo=16*l5-4*u239
pihi=Q(314159265359,10**11)
assert 16*u5-4*l239<pihi
rlo,rhi=sb(Q(3,2))
vl={1:Q(77759,10000),2:Q(78153,10000),3:Q(77943,10000)}
vu={1:Q(33274,10000),2:Q(3288,1000),3:Q(3309,1000)}
vb=Q(39247,5000)
vp=Q(19621,2500)
vm=Q(7839,1000)
lam=Q(1,2000000)
g_other=Q(9297,10**10)
assert 9*pilo*pilo/8-Q(32539,10000)>vb>vp
assert all(9*pilo*pilo/8-vu[m]>vl[m] for m in vl)
assert g_other+lam*(vl[1]-vp)>0
core_radius=Q(501473,250000)
b=-Q(137,500)
left=Q(102597,50000)
right=Q(49,20)
assert 2<core_radius<left<right and left*left<6<right*right
assert left*left+4>core_radius**2 and 8>right*right

def hole(d):
    s=(d*d+core_radius*core_radius-4)/(2*d*core_radius)
    assert -1<s<1
    D=pmul(pmul([1,1],[-s,1]),pmul([-b,1],[-b,1]))
    c4=Q(5,16)
    c3=D[3]/2
    c2=Q(3,4)*(D[2]+Q(3,4))
    c1=D[1]+c3
    c0=D[0]+c2/3-Q(1,16)
    if c0<=0:
        return Q(0)
    denom=sum(c*c/z for c,z in zip((c1,c2,c3,c4),a))
    assert denom>0
    return (24*c0)**2/denom

def cap_upper(d):
    H=rhi-d/2
    if H<=0:
        return Q(0)
    h=max(0,rlo-d/2)
    rad=sb((2*rhi)**3*H**5)[1]
    return Q(8,15)*pihi*rad*(1-5*h/(14*rhi))

all_gaps=[]
for m,expected in ((1,7),(2,12),(3,38)):
    stack=[(left,right,0)]
    leaves=[]
    while stack:
        lo,hi,dep=stack.pop()
        v_floor=max(vl[m],vb-m*cap_upper(lo))
        gap=hole(hi)+lam*(v_floor-vp)
        if gap>0:
            leaves.append((lo,hi,gap))
            continue
        assert dep<9, (m,lo,hi,gap)
        mid=(lo+hi)/2
        stack.extend(((mid,hi,dep+1),(lo,mid,dep+1)))
    assert len(leaves)==expected
    assert leaves[0][0]==left and leaves[-1][1]==right
    assert all(leaves[k][1]==leaves[k+1][0] for k in range(expected-1))
    g=min(row[2] for row in leaves)
    all_gaps.append(g)
    print("M",24+m,"leaves",expected,"minimum positive gap >",
          g.numerator*10**15//g.denominator,"/ 10^15")
assert min(all_gaps)> Q(681,10**13)
assert lam*(vp-vm)/8==Q(47,80000000000)
print("All binding crowded cases pay the joint ledger; no numerical quadrature.")

cap = upstream["old"] - lam*(vp-vm)/8
record = json.loads((here/"certificate.json").read_text())
previous = json.loads((parent/"certificate.json").read_text())
assert upstream["upper"] == Q(previous["exact_density_upper_bound"])
assert len(upstream["floors"]) == 124 and upstream["gap"] > g_other
assert Q(record["exact_density_upper_bound"]) == cap
assert upstream["upper"] - cap == Q(record["exact_improvement_over_predecessor"])
assert Q(143567,245000000000000) == upstream["upper"] - cap
assert pihi*pihi/(2*vm) < cap < Q(record["strict_density_upper_bound"])
assert Q(record["strict_density_upper_bound"]) == Q("0.629520189074")
print("Strict unrestricted density bound: 0.629520189074.")
