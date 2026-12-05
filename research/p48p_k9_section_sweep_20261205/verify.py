#!/usr/bin/env python3
"""Replay the literal P48p/K9 section sample. Requires Node and g++."""
from collections import Counter
from fractions import Fraction
from math import sqrt
from pathlib import Path
import os
import sys
import subprocess as sp
import tempfile

P = Path(__file__).resolve().parent
NODE = os.environ.get('NODE', 'node')
CXX = os.environ.get('CXX', 'g++')
assert __debug__


def run(cmd, **kw):
    return sp.run(cmd, check=True, **kw)


def det(rows):
    a = [list(map(Fraction, r)) for r in rows]
    d = Fraction(1)
    for i in range(len(a)):
        k = next((j for j in range(i, len(a)) if a[j][i]), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k] = a[k], a[i]
            d = -d
        d *= a[i][i]
        for j in range(i+1, len(a)):
            t = a[j][i]/a[i][i]
            for k in range(i+1, len(a)):
                a[j][k] -= t*a[i][k]
    return d


def check_frames(file, n):
    for line in file.read_text().splitlines():
        _, D, *x = map(int, line.split())
        b = [x[9*i:9*i+9] for i in range(n)]
        assert len(x)==9*n+n*n
        G = [[sum(s*v*w for s,v,w in zip([5]*8+[2],a,c))
              for c in b] for a in b]
        assert all(g%60==0 for r in G for g in r)
        assert det([[g//60 for g in r] for r in G])==D


def check_rank1(shfile, localfile):
    clipped = {}
    for ln in localfile.read_text().splitlines():
        w,i,*z=map(int,ln.split())
        assert (w,i) not in clipped and len(z)>=9 and (len(z)-9)%2==0
        clipped[w,i]=(z[:9],dict(zip(z[9::2],z[10::2])))
    counts=Counter()
    best=(Fraction(0),None)
    latbest=(Fraction(0),None)
    # Work with density ratios squared, eliminating all radicals and pi.
    for ln in shfile.read_text().splitlines():
        a=list(map(int,ln.split()))
        w,i=a[:2];v=a[2:11];d=a[11:]
        assert len(d)==w//2+1 and d[0]==6*w
        x,t=clipped.pop((w,i))
        assert x==v and set(t)=={r for r,h in enumerate(d) if r and h>=12*w-r*r and r*r>6*w}
        for r,h in t.items():
            assert 0<h<=d[r]
            d[r]=h
        def dist(a,b):
            k=abs(a-b)
            return d[min(k,w-k)]
        top=[1,6*w,[0]]
        def larger(s,h):
            return s*s*h**47>top[0]**2*top[1]**47
        for h in sorted(set(d),reverse=True):
            def search(U,L):
                if larger(len(L),h):
                    top[:]=len(L),h,L
                while larger(len(U)+len(L),h):
                    z,*U=U
                    search([y for y in U if dist(z,y)>=h],L+[z])
            search([u for u in range(1,w) if dist(u,0)>=h],[0])
        m,h,packet=top
        b=Fraction(2*m*m,w)*Fraction(8*h,47*w)**47
        assert b<1
        if b>best[0]:
            best=(b,(w,i,m,h,packet))
        for m in range(1,w+1):
            if w%m:
                continue
            h=min(dist(0,u) for u in range(0,w,w//m))
            b=Fraction(6*m*m,w)*Fraction(h,6*w)**47
            assert b<1
            if b>latbest[0]:
                latbest=(b,(w,i,m,h))
        counts[w]+=1
    assert not clipped and counts=={w:120 for w in range(22,53,2)}
    print('47D exact count',sum(counts.values()),'best unrestricted ratio',sqrt(best[0]),best[1],
          'best lattice ratio',sqrt(latbest[0]),latbest[1],flush=True)


def main():
    H=run([NODE,P/'atlas.js'],capture_output=True).stdout
    assert len(H.split())==21870
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        for R in (4,6,7,8):
            f=P/f'frames{R}.txt'
            check_frames(f,R)
            exe=tmp/'run'
            run([CXX,'-O3','-std=c++17',f'-DR={R}',P/'transfer.cpp','-o',exe])
            dat=tmp/'data'
            with dat.open('wb') as fh:
                run([exe,f],input=H,stdout=fh)
            if R==4:
                run([NODE,P/'check44.js',dat])
                run([sys.executable,P/'check45.py',dat])
            else:
                run([NODE,P/'check_exceptional.js',dat,str(R)])
        for src in ('rank1_shell','rank1_local'):
            run([CXX,'-O3','-std=c++17',P/(src+'.cpp'),'-o',tmp/src])
        shfile=tmp/'shell.txt'
        with shfile.open('wb') as sh:
            run([tmp/'rank1_shell',P/'rank1_frames.txt'],input=H,stdout=sh)
        pick=tmp/'queries.txt'
        with pick.open('w') as f:
            for ln in shfile.read_text().splitlines():
                a=list(map(int,ln.split())); w,i=a[:2];v=a[2:11];d=a[11:]
                L=[(r,h) for r,h in enumerate(d) if r and h>=12*w-r*r and r*r>6*w]
                print(w,i,len(L),*v,*(x for t in L for x in t),file=f)
        localfile=tmp/'local.txt'
        with localfile.open('wb') as f:
            run([tmp/'rank1_local',pick],input=H,stdout=f)
        check_rank1(shfile,localfile)
    print('PASS 40–42D, 44–45D and 47D sampled-carrier certificates',flush=True)


if __name__=='__main__':
    main()
