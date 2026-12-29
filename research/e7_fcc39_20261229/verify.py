"""Exact construction and optional replay of the upper bound for five E7 blocks."""
import argparse
from fractions import Fraction
import importlib.util
from itertools import product
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Matrix

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"e7_triangular38_20261212"/"verify.py"
spec = importlib.util.spec_from_file_location("triangular", SOURCE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
check = base.check
# Squared lengths multiplied by four. The last three basis vectors
# form a face-centred cubic lattice in its equilateral basis.
NORMAL = np.array([[2,0,0,0],[0,6,3,3],[0,3,6,3],[0,3,3,6]],dtype=np.int64)
LIFTS = [([82]*5,3036), ([86,10,52,104,41],434),
         ([19]*5,7116), ([39,123,69,25,88],1606)]
PARITIES = np.array([base.phase(x) for x in range(128)])
TAGS = np.array([[base.tag(j,x) for x in range(128)] for j in range(5)])


def shifts():
    rows = []
    for masks,s in LIFTS:
        y=(s>>6)&63
        p=[base.phase((s&63)^y^((s>>12)<<6)), base.phase(y), 0, 0, 0]
        rep=np.array([base.bits(x) for x in p])
        check(base.syndrome(rep)==s, "lift syndrome")
        rows.append(2*rep + np.array([base.bits(x) for x in masks]))
    return np.array(rows)


def basis(t):
    b = np.array(json.loads((HERE/"basis.json").read_text()))
    check(b.dtype.kind=="i" and b.shape==(39,39) and abs(b).max()<=16, "basis entries")
    x,y = b[:,:35], b[:,35:]
    z = x-y@t.reshape(4,35)
    check(not (z%2).any() and all(base.syndrome(u//2)==0 for u in z), "membership")
    check(abs(Matrix(b.tolist()).det(method="domain-ge"))==2**48, "basis index")
    g = x@np.kron(np.eye(5,dtype=int),base.G)@x.T + y@NORMAL@y.T
    check(g.tolist()==json.loads((HERE/"gram_times_four.json").read_text()),"Gram data")
    det = int(Matrix(g.tolist()).det(method="domain-ge"))
    check(det==4**39 * 27 * 2**26,"Gram determinant")


def word(v):
    return sum((int(x)&3)<<(2*i) for i,x in enumerate(v))


def contacts(t,cost,count,zero_shell):
    twice=np.array([word(2*np.array(base.bits(p))) for p in PARITIES])
    ids=np.arange(8192,dtype=np.int32)
    tab=[(row[:,None]^ids).astype(np.int32) for row in TAGS]

    def depth(z,first=None):
        d=np.full(8192,1000,dtype=np.int16)
        m=np.zeros(8192,dtype=np.int64)
        d[0],m[0]=0,1
        for i,b in enumerate(z):
            if first is not None and i<first:
                continue
            keys=word(b)^twice
            ix=tab[i]
            if i==first:
                ix,keys=ix[1:],keys[1:]
            q=d[ix]+cost[keys,None]
            d=q.min(axis=0)
            check(int(m.max())*int(count[keys].sum())<2**63,"multiplicity bound")
            m=np.where(q==d,m[ix]*count[keys,None],0).sum(axis=0)
        return int(d[0]),int(m[0])

    h=5*zero_shell
    for i in range(5):
        d,m=depth(np.zeros((5,7),dtype=int),i)
        check(d>=32,"horizontal minimum")
        if d==32:
            h+=m
    shells={0:h}
    cache={}
    for v in product(range(-4,5),range(-3,4),range(-3,4),range(-3,4)):
        q=int(v@NORMAL@v)
        if not 0<q<=32:
            continue
        key=min(tuple(a%4 for a in v),tuple(-a%4 for a in v))
        if key not in cache:
            cache[key]=depth(sum(x*k for x,k in zip(t,key)))
        d,m=cache[key]
        check(d+q>=32,"short vector in layer "+str(v))
        if d+q==32:
            shells[q]=shells.get(q,0)+m
    check(sum(shells.values())==538768,"contact count")
    print("Contacts by 4 times vertical norm",dict(sorted(shells.items())))


def symmetry(cost):
    # A shift is a binary mask divided by two plus an integral parity label.
    # Work in field-label order in both indices.
    a=np.array([word(base.bits(p)) for p in PARITIES])
    d=cost[a[:,None]^(2*a[None,:])]
    f=[0,1,14,15,22,23,24,25]
    mul=base.multiply
    check(all(mul(x,y) in f and x^y in f for x in f for y in f),"subfield")
    xy={x^mul(2,y):(x,y) for x in f for y in f}
    check(len(xy)==64,"basis over F8")
    q=(d[0]//8)%2
    generators=[]
    for b in f:
        # x,y -> y,x+b*y. The b=0 matrix interchanges the coordinates.
        T=np.array([xy[i][1]^mul(2,xy[i][0]^mul(b,xy[i][1])) for i in range(64)])
        p=T+64*(q[:64]^q[T])
        p=np.r_[p,p^64]
        u=np.arange(128)
        check(len(set(p))==128 and p[64]==64 and np.array_equal(p[u[:,None]^u],
              p[:,None]^p),"binary map")
        for b0 in f:
            check(all((p[mul(b0,i)]&63)==mul(b0,int(p[i])&63)
                      for i in range(64)),"commuting with slopes")
        for i in range(128):
            # A carry may depend on the mask but is constant in the label.
            v=d[p[i]]
            off=np.where(v==d[i,0])[0]
            check(np.any(np.all(v[p^off[:,None]]==d[i],axis=1)),"local cost transport")
        generators.append(p)
    return d,generators


def high_masks(cost):
    d,maps=symmetry(cost)
    # Column order leaves slope zero for the final minimization.
    tables=[*TAGS[[1,2,3,4,0]].ravel(),*d.ravel()]
    with TemporaryDirectory() as work:
        exe=Path(work)/"masks"
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-march=native",
                        "-fopenmp",str(HERE/"masks.cpp"),"-o",str(exe)],check=True)
        run=subprocess.run([exe],input=" ".join(map(str,tables)),text=True,check=True,
                           stdout=subprocess.PIPE,
                           env=dict(os.environ,OMP_NUM_THREADS=os.getenv("OMP_NUM_THREADS","6")))
    high=set()
    deep=set()
    for row in run.stdout.splitlines():
        *a,h=map(int,row.split())
        check(len(a)==5 and 26<=h<=30,"depth range")
        high.add(tuple(a))
        if h>=28:
            deep.add(tuple(a))
    def expand(s):
        queue=list(s)
        for t in queue:
            for m in maps:
                u=tuple(int(m[i]) for i in t)
                if u not in s:
                    queue.append(u)
                    s.add(u)
    expand(high)
    expand(deep)
    check((len(high),len(deep))==(46379,316),"deep mask census")
    def packed(masks):
        return {sum(x<<(7*i) for i,x in enumerate(row)) for row in masks}
    all_high=packed(high)
    for t in packed(deep):
        check(not any((s^t) in all_high for s in all_high),"compatible deep triangle")
    print("PASS, 46379 masks at 13/2 or above, 316 at 7 or above, no deep triangle")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound",action="store_true",help="also prove the matching upper bound")
    args=parser.parse_args()
    t=shifts()
    basis(t)
    tables=base.local_minima()
    contacts(t,*tables)
    print("PASS 39D, minimum 8, centre density squared",Fraction(2**39,27*2**26),flush=True)
    if args.bound:
        high_masks(tables[0])
        from geometry import prove
        prove()
