#!/usr/bin/env python3
"""Optimize cyclic one-direction extensions of each rank-four carrier."""
from pathlib import Path
import sys

assert __debug__
tested = ties = 0

for line in Path(sys.argv[1]).read_text().splitlines():
    a=list(map(int,line.split()))
    frame,D,size=a[:3]
    Q=dict(zip(a[3::2],a[4::2]))
    assert len(Q)==size==D and Q[0]==0
    top=360*D
    powers=[D**r for r in (3,2,1,0)]
    vectors={k:tuple(k//r%D for r in powers) for k in Q}
    def key(v):
        return sum((x%D)*r for x,r in zip(v,powers))
    assert 108<6*D  # the trivial cyclic generator cannot match
    for k,v in vectors.items():
        if not k or key(-x for x in v)<k:
            continue
        row=[]
        u=v
        j=k
        while j:
            row.append(Q[j])
            u=tuple((a+b)%D for a,b in zip(u,v))
            j=key(u)
            assert len(row)<D
        n=len(row)+1
        # The lower envelope is in decreasing order of slope.
        hull=[(n*n,0,0,1)]
        for q in reversed(range(n//2+1)):
            s=q*q
            b=row[q-1] if q else top
            while hull:
                S,B,U,V=hull[-1]
                x,y=b-B,S-s
                assert y>0
                if x*V>U*y:
                    break
                hull.pop()
            assert hull
            hull.append((s,b,x,y))
        tested+=1
        for s,b,x,y in hull[1:]:
            if x>6480*y:
                continue
            assert x>0
            h=b*y+s*x
            lhs=6480*h**45
            rhs=top**45*x*y**44
            assert lhs<=rhs, (frame,k,s,b,x,y)
            ties+=lhs==rhs

assert (tested,ties)==(196753,489)
print('45D exact cyclic stacks:',tested,'generators after sign reduction,',ties,'matching optima, no improvement',flush=True)
