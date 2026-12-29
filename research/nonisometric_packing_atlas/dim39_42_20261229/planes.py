"""Finite ternary geometry for the full-contact 41D and 42D packings."""
from collections import Counter
from itertools import product

import numpy as np
from sympy import Matrix

PACK = 3**np.arange(8)
TAGS = np.arange(3**8)[:,None]//PACK%3


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def orbits(family, actions):
    family = set(family)
    result = []
    while family:
        orbit = [family.pop()]
        for p in orbit:
            for a in actions:
                q = tuple(sorted(a[list(p)].tolist()))
                if q in family:
                    orbit.append(q)
                    family.remove(q)
        result.append((min(orbit),len(orbit)))
    return sorted(result)


def label_planes(d):
    # Two distinct consecutive roots of a nonlinear closed three-step walk.
    rs = TAGS[d==16]
    planes = set()
    for r in rs:
        for s in rs[d[(r+rs)%3@PACK]==16]:
            if np.array_equal(r,s):
                continue
            p = (np.array([i*r+k*s for i,k in product(range(3),repeat=2)])%3)@PACK
            planes.add(tuple(sorted(p.tolist())))
    check(len(planes)==1120,"ternary plane count")
    for p in planes:
        check(Counter(d[list(p)])=={0:1,12:2,16:6},"plane types")
    return planes


def actions_and_lines(data,g,j,c,d):
    inv = np.array(Matrix(c[:,:8].tolist()).inv_mod(3).tolist(),dtype=np.int64)
    actions = []
    for a in np.asarray(data["dual_isometries"],dtype=np.int64):
        w = (c@g//3)@a@j
        z = w[:,:8]@inv%3
        check(not ((z@c-w)%3).any(),"label action")
        perm = (TAGS@z%3)@PACK
        check(len(set(perm))==len(TAGS) and np.array_equal(d[perm],d),"permutation")
        actions.append(perm)
    lines = []
    for h,count in [(16,5),(12,35)]:
        keys = np.flatnonzero(d==h)
        family = {tuple(sorted((x,(-TAGS[x]%3)@PACK))) for x in keys}
        reps = orbits(family,actions)
        check(len(reps)==count and 2*sum(n for _,n in reps)==len(keys),"line orbits")
        lines.extend((h,TAGS[p[0]]) for p,_ in reps)
    return actions,lines


def distinguish(data,c,records,pairs):
    # Each class of sections is intrinsic. Count its normal lines pairing
    # integrally with every label in the given plane.
    words = TAGS[[list(p) for p,_ in pairs]]
    isometries = np.asarray(data["dual_isometries"],dtype=np.int64)
    invariants = []
    for item in records:
        queue = [np.array(item["normal"],dtype=np.int64)]
        seen = {tuple(queue[0]),tuple(-queue[0])}
        for u in queue:
            for a in isometries:
                v = u@a
                if tuple(v) not in seen:
                    queue.append(v)
                    seen.update([tuple(v),tuple(-v)])
        check(len(queue)==item["lines"],"normal orbit")
        z = (words@c@np.array(queue).T)%3
        invariants.append((z==0).all(axis=1).sum(axis=1))
        if len(set(map(tuple,np.array(invariants).T)))==len(pairs):
            break
    check(len(invariants)==6,"distinguishing section list")
    return np.array(invariants).T.tolist()


def patterns():
    """Enumerate the site permutations, quotient by explicit isometries."""
    sites = list(product(range(3),repeat=2))  # (r,k) = (i-j,i)
    space = set()
    for s in product((1,-1),repeat=3):
        for b in product(range(3),repeat=3):
            space.add(tuple((s[r]*k+b[r])%3 for r,k in sites))
    check(len(space)==216,"pattern count")
    sizes = {}
    while space:
        p = space.pop()
        orbit = set()
        # Pull back by a triangular lattice isometry and a site shift.
        # Multiply the horizontal space by e and translate the labels.
        for e,f in product((1,-1),repeat=2):
            for m,u,v,w in product(range(3),repeat=4):
                q = tuple((e*p[3*((e*r+u)%3)+(f*k+m*r+v)%3]+w)%3 for r,k in sites)
                orbit.add(q)
        check(orbit-{p}<=space,"pattern orbit")
        space.difference_update(orbit)
        periods = 0
        for u,v in sites:
            changes = {(p[3*((r+u)%3)+(k+v)%3]-p[3*r+k])%3 for r,k in sites}
            periods += len(changes)==1
        check(9//periods not in sizes,"period class collision")
        sizes[9//periods] = len(orbit)
    check(sizes=={1:18,3:36,9:162},"pattern types")


def catalogue(data,g,j,c,d,records):
    check(not ((d+(TAGS*TAGS).sum(1))%3).any(),"quadratic label convention")
    actions,lines = actions_and_lines(data,g,j,c,d)
    pairs = orbits(label_planes(d),actions)
    check(len(pairs)==35 and sum(n for _,n in pairs)==1120,"plane orbits")
    keys = distinguish(data,c,records,pairs)
    check(len(set(map(tuple,keys)))==len(pairs),"plane invariant collision")
    patterns()
    out = []
    for (p,n),key in zip(pairs,keys):
        root = next(i for i in p if d[i]==16)
        a = next(i for i in p if d[i]==12)
        out.append(dict(root=TAGS[root].tolist(),isotropic=TAGS[a].tolist(),
                        planes=n,orthogonal_lines=key))
    print("1,120 ternary planes in 35 isometry classes, 216 permutations in 3 types")
    return out,lines
