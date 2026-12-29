"""Recompute the 39D classification and the 41D and 42D layer alphabet."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Matrix

import planes

HERE = Path(__file__).resolve().parent
SCALE = 16384
N = 40


def check(ok, message):
    if not ok:
        raise ValueError(message)


def as_int(a):
    check(all(z.is_Integer for z in a), "nonintegral matrix")
    return np.array(a.tolist(), dtype=np.int64)


def lattice():
    data = json.loads((HERE / "lattice.json").read_text())
    g = Matrix(data["gram"])
    check(g.shape == (N, N) and g == g.T and g.det(method="domain-ge") == 3**8,
          "primal determinant")
    j = as_int(3*g.inv())
    g = as_int(g)
    check(not (g.diagonal() % 2).any() and not (j.diagonal() % 2).any(), "evenness")
    return data, g, j


def enumerate_shell(executable, gram, change, cap, count, phase=None):
    """Take one sign on a lattice, or all vectors of a specific mod-three coset."""
    t = Matrix(change)
    check(t.shape == (N,N) and abs(t.det(method="domain-ge")) == 1, "basis change")
    b = t*Matrix(gram.tolist())*t.T
    low, d = b.LDLdecomposition(hermitian=False)
    check(all(z > 0 for z in d.diagonal()) and low*d*low.T == b, "positive LDL")
    inv = b.inv()
    limits = [isqrt(int(cap*inv[i,i])) for i in range(N)]
    # Truncate each coefficient of L towards zero. The absolute error
    # after scaling is bounded by the sum of the later coefficient caps.
    coeff = [[int(SCALE*low[i,k]) if k<i else 0 for k in range(N)] for i in range(N)]
    err = [sum(limits[k+1:]) for k in range(N)]
    weight = [int(SCALE*d[k,k]) for k in range(N)]
    check(max(limits) < 128 and min(weight) > 0 and max(weight) < 2**30, "LDL bounds")
    check(max(map(abs,b)) < 1000 and max(map(abs,t)) < 128, "matrix bounds")
    for k in range(N):
        offset = sum(limits[i]*abs(coeff[i][k]) for i in range(k+1,N))
        check(offset < 2**30 and max(abs(row[k]) for row in coeff) < 2**30,
              "partial sum range")
        check(weight[k]*(offset + SCALE*limits[k])**2 < 2**63, "term range")
    step = 1 if phase is None else 3
    residue = np.zeros(N,dtype=np.int64) if phase is None else phase@as_int(t.inv())%3
    args = [cap, step, *b, *sum(coeff, []), *weight, *err, *limits, *residue]
    run = subprocess.run([executable], input=" ".join(map(str,args)).encode(),
                         env=dict(os.environ, OMP_NUM_THREADS=os.getenv("OMP_NUM_THREADS","4")),
                         stdout=subprocess.PIPE, check=True)
    y = np.frombuffer(run.stdout,dtype=np.int8).reshape(-1,N)
    check(len(y) == count, "shell length")
    # Block the multiplication to avoid large temporary arrays.
    x = np.empty(y.shape, dtype=np.int32)
    B, T = as_int(b), as_int(t)
    for indices in np.array_split(np.arange(len(y)), 32):
        block = y[indices].astype(np.int64)
        check(np.all((block @ B * block).sum(1) == cap), "shorter vector")
        x[indices] = block @ T
    check(np.max(np.abs(x)) < 128, "shell coordinate bound")
    if phase is not None:
        check(not ((x-phase)%3).any(),"coset membership")
    else:
        print(f"Squared norm {cap}, {2*len(x):,} signed vectors", flush=True)
    return x


def shells(data,g,j,write):
    with TemporaryDirectory() as work:
        exe = Path(work)/"shell"
        subprocess.run([os.environ.get("CXX","g++"), "-std=c++17", "-O3",
                        "-fopenmp", str(HERE/"shell.cpp"), "-o", str(exe)],check=True)
        short = enumerate_shell(exe,j,data["dual_change"],10,15120)
        primal = enumerate_shell(exe,g,data["primal_change"],6,546000)
        records = classify(data,g,j,primal,short)
        store_records("sections.json",records,write)
        c,d = distances(data,g,j,short)
        reps,lines = planes.catalogue(data,g,j,c,d,records)
        store_records("planes.json",reps,write)
        for h,label in lines:
            n = 495 if h==12 else 116235
            enumerate_shell(exe,g,data["primal_change"],3*h,n,label@c%3)
        print("Verified contact multiplicities on all 40 line orbits",flush=True)
    return short,records,c,d,reps


def store_records(name,records,write):
    path = HERE/name
    code = "[\n"+",\n".join("  "+json.dumps(row,sort_keys=True) for row in records)+"\n]\n"
    if write:
        path.write_text(code)
    check(path.read_text()==code,"stored "+name)


def classify(data, g, j, primal, dual):
    """Prove an upper count by actions, then distinguish all representatives."""
    transforms = np.asarray(data["dual_isometries"],dtype=np.int64)
    check(abs(transforms).max() < 128, "isometry size")
    for a in transforms:
        check(np.array_equal(a @ j @ a.T, j), "isometry")
    # Use both signs in the dictionary, and work on unoriented lines.
    lookup = {y.tobytes(): k for k,x in enumerate(dual) for y in (x,-x)}
    check(len(lookup)==2*len(dual), "duplicate dual line")
    generators = [[lookup[y.tobytes()] for y in (dual@a).astype(np.int32)]
                  for a in transforms]
    unseen = set(range(len(dual)))
    representatives = []
    original = np.eye(N,dtype=np.int32)[-1]
    ref = lookup[original.tobytes()]
    while unseen:
        orbit = [unseen.pop()]
        for x in orbit:
            for perm in generators:
                y = perm[x]
                if y in unseen:
                    orbit.append(y)
                    unseen.remove(y)
        pts = dual[orbit]
        pts = np.vstack((pts,-pts))
        if ref in orbit:
            u = original
        else:
            u = min(pts, key=lambda x: (int(x@x),tuple(x)))
        representatives.append((u,len(orbit)))

    records = []
    keys = set()
    for u,n in representatives:
        check(1 in abs(u), "nonprimitive normal")
        # In primal coordinates u acts by the ordinary integer dot product.
        kissing = 2*int(np.count_nonzero(primal @ u == 0))
        check(kissing>0, "section must inherit squared minimum 6")
        products = dual @ (j@u)
        # Unique representatives of the shortest projected shell at dot +5.
        y = np.vstack((dual[products==5],-dual[products==-5]))
        n4 = 2*int(np.count_nonzero(abs(products)==4))
        ip, multiplicity = np.unique(2*(y@j@y.T)-5,return_counts=True)
        signature = tuple(zip(ip.tolist(),multiplicity.tolist()))
        key = (kissing,len(y),n4,signature)
        check(key not in keys, "unresolved pair of sections")
        keys.add(key)
        records.append(dict(kissing=kissing, dual_5_2=len(y), dual_14_5=n4,
                            six_times_dual_inner_products=dict(signature),
                            lines=n, normal=u.tolist()))
    check(Counter(a["lines"] for a in records)=={72:26,144:92},"orbit sizes")
    records.sort(key=lambda t: (t["kissing"], t["dual_5_2"], t["dual_14_5"], t["normal"]))
    counts = [a["kissing"] for a in records]
    check((len(set(counts)),min(counts),max(counts))==(81,604352,605104), "contacts")
    check(next(t["kissing"] for t in records if t["normal"]==original.tolist()) == 604644,
          "reference section")
    print(f"39D, {len(keys)} isometry classes, {len(set(counts))} contact counts")
    return records


def roots():
    # Coordinates are doubled. Reducing the resulting vectors modulo 3
    # permutes signs but preserves the root set.
    eye = 2*np.eye(8,dtype=int)
    r = [a*eye[i]+b*eye[k] for i in range(8) for k in range(i)
         for a,b in product([1,-1],repeat=2)]
    r += [v for v in product([1,-1], repeat=8) if sum(v)%4==0]
    return np.array(r,dtype=np.int64)


def distances(data,g,j,dual):
    c = np.array(data["colour_map"],dtype=np.int64)
    check(c.shape==(8,N) and abs(c).max() <= 2 and not (c@g%3).any(), "dual labels")
    inv = as_int(Matrix(c[:,:8].tolist()).inv_mod(3))
    # Label v means the translate with coefficient row (v C)/3.
    tags = np.arange(3**8)[:,None]//(3**np.arange(8))%3
    u = tags@c%3
    norms = (u@g*u).sum(1)
    check(not (norms%3).any(), "phase denominators")
    residue = (norms//3)%6
    q = np.vstack((dual,-dual)).astype(np.int64)
    v = (q@j[:,:8])@inv%3
    check(not ((v@c-q@j)%3).any(), "representative mismatch")
    pack = 3**np.arange(8)
    d = np.full(3**8,100,dtype=int)
    d[0] = 0
    d[v@pack] = 10
    # Explicit upper witnesses, all sums of two vectors from the shell.
    anchors = sorted(range(len(q)),key=lambda i:tuple(q[i]))
    for i in anchors:
        ip = q@(j@q[i])
        for h in (-4,-3,-2):
            keys = (v[ip==h]+v[i])%3@pack
            d[keys] = np.minimum(d[keys],20+2*h)
        if d.max() < 100:
            break
    # These are the first possible norms in each progression after the
    # exhaustive shell through 10. The d=16 classes must miss that shell.
    check(np.array_equal(d%6,residue) and d.max()<=16, "coset witnesses")
    check(Counter(d)=={0:1,10:1920,12:2240,14:2160,16:240}, "coset counts")
    r = roots()%3
    check(set(np.where(d==16)[0])==set(r@pack), "deep root labels")
    check(np.all(d[((r[:,None,:]+r[None,:,:])%3)@pack] != 10), "two-step distances")
    print("40D horizontal squared distances times three", sorted(Counter(d.tolist()).items()))
    return c,d


def section_gram(g,u):
    """A basis of the complete section, using a unit pivot."""
    u = np.asarray(u,dtype=np.int64)
    p = int(np.flatnonzero(abs(u)==1)[0])
    t = np.delete(np.eye(N,dtype=np.int64),p,axis=0)
    t[:,p] = -(t@u)*u[p]
    check(not (t@u).any(), "section basis")
    gram = t@g@t.T
    check(Matrix(gram.tolist()).det(method="domain-ge")==21870, "section determinant")
    return gram


TYPES = [(41,3),(42,3),(42,9)]


def motif(dim,primitive,c,d,plane):
    k = dim-N
    sites = list(product(range(3),repeat=k))
    root = np.asarray(plane["root"],dtype=np.int64)
    a = np.asarray(plane["isotropic"],dtype=np.int64)
    if k==1:
        labels = np.array([0*root,root,2*root+a])
        normal = np.array([[2]])
    else:
        def colour(i,j):
            r = (i-j)%3
            if primitive==3:
                return r*root + (i+(r==2))*a
            return r*root + i*(1 if r!=2 else -1)*a
        labels = np.array([colour(i,j) for i,j in sites])
        normal = np.array([[2,1],[1,2]])
    rows = np.hstack((labels@c%3,np.array(sites,dtype=int)))
    check(len(set(map(tuple,labels%3)))==len(rows), "colour distinctness")
    index = {x:i for i,x in enumerate(sites)}
    periods = 0
    for shift in sites:
        def delta(x):
            z = tuple((a+b)%3 for a,b in zip(x,shift))
            return tuple((labels[index[z]]-labels[index[x]])%3)
        periods += len({delta(x) for x in sites})==1
    check(periods*primitive==len(sites),"full translation group")
    contacts = np.full(len(rows),1092000,dtype=np.int64)
    pack = 3**np.arange(8)
    for v in product(range(-4,5),repeat=k):
        q = int(v@normal@v)
        if not 0 < q <= 18:
            continue
        for i,x in enumerate(sites):
            z = index[tuple((a+b)%3 for a,b in zip(x,v))]
            tag = (labels[i]-labels[z])%3
            key = tag@pack
            check(q+d[key]>=18,"layer separation")
            if q+d[key]==18:
                contacts[i] += {0:1,12:495,16:116235}[d[key]]
    k = {41:1324472,42:1792386}[dim]
    check(np.all(contacts==k),"periodic contacts")
    return normal,rows,k


def verify_switches(d):
    # Check every allowed pair including arbitrary, inconsistent choices
    # on different edges. For 42D the last two sites share one axis.
    axes = np.eye(8,dtype=int)
    pack = 3**np.arange(8)
    for dim in (41,42):
        k=dim-N
        for p in product(range(3),repeat=k):
            def palette(t):
                if k==1:
                    return [axes[2*t[0]], axes[2*t[0]+1]]
                i,z=t
                bank=(i-z)%3
                if bank==2 and i>0:
                    return [axes[7]*(1 if i==1 else -1)]
                a=axes[3*bank+i]
                return [a,-a]
            for v in product(range(-4,5),repeat=k):
                q=sum(a*a for a in v)+(v[0]*v[1] if k==2 else 0)
                if not 0<q<9:
                    continue
                z=tuple((a+b)%3 for a,b in zip(p,v))
                for a,b in product(palette(p),palette(z)):
                    check(d[((a-b)%3)@pack]+2*q>=18,"invalid switch")
        print(dim,"all local choices verified")


def export(folder,g,records,c,d,reps,all_classes):
    folder.mkdir(parents=True,exist_ok=True)
    for i,row in enumerate(records):
        if not all_classes and i not in (0,len(records)-1):
            continue
        gram = section_gram(g,row["normal"])
        data = {"dimension":39,"gram_matrix":gram.tolist(),
                "minimum_squared":6,"kissing_number":row["kissing"]}
        filename = f"39-class-{i+1:03}" if all_classes else f"39-{row['kissing']}"
        (folder/f"{filename}.json").write_text(json.dumps(data)+"\n")
    for dim,primitive in TYPES:
        for i,plane in enumerate(reps if all_classes else reps[:1]):
            normal,rows,k = motif(dim,primitive,c,d,plane)
            per = np.zeros((dim,dim),dtype=np.int64)
            per[:N,:N] = g
            per[N:,N:] = 3*normal
            check(Matrix(per.tolist()).det(method="domain-ge")==
                  {41:4374,42:2187}[dim]*len(rows)**2,"period determinant")
            data = {"dimension":dim,"minimum_squared":6,"kissing_number":k,
                    "centers_per_primitive_cell":primitive,"gram_matrix":per.tolist(),
                    "translations_times_3":((rows-rows[0])%3).tolist()}
            name = f"{dim}-periodic" if (dim,primitive)!=(42,3) else "42-three"
            if all_classes:
                name += f"-plane-{i+1:02}"
            (folder/f"{name}.json").write_text(json.dumps(data)+"\n")


def motif_bounds(records,dual,j):
    """Check all multiple-translate competitors in the 118 discriminant groups."""
    order = 21870
    # The first excluded size is one above the integer square root.
    caps = [min(order,isqrt(81*160**39//(180-b)**39)) for b in range(180)]+[order]
    q = np.unique(np.vstack((dual,-dual)),axis=0).astype(np.int64)
    w = q@j
    check(q.shape==(30240,N) and abs(w).max() < 128,"signed shell products")
    v = w[:,:8]%3
    pack = 3**np.arange(7)
    stream = bytearray()

    def send(a):
        stream.extend(np.array(a,dtype=np.int32).tobytes())

    send([len(records)])
    send(caps)
    send(q)
    send(w)
    for row in records:
        u = np.array(row["normal"],dtype=np.int64)
        a = u@j
        check(a@u==10,"normal length")
        y = a[:8]%3
        p = int(np.flatnonzero(y)[0])
        # Drop the pivot after reducing modulo the line of u.
        words = np.delete((v-v[:,p,None]*y[p]*y)%3,p,axis=1)@pack
        d = q@a
        check(abs(d).max()==10,"pairing with normal")
        send(10*words+d%10)
        send(d)
    with TemporaryDirectory() as work:
        exe = Path(work)/"motifs"
        subprocess.run([os.environ.get("CXX","g++"), "-std=c++17", "-O3",
                        "-march=native","-fopenmp", str(HERE/"motifs.cpp"), "-o", str(exe)],
                       check=True)
        subprocess.run([exe],input=stream,check=True,
                       env=dict(os.environ,OMP_NUM_THREADS=os.getenv("OMP_NUM_THREADS","4")))


def densities():
    for n,det,expected in [(39,21870,Fraction(3**32,5*2**40)),
                           (41,4374,Fraction(3**34,2**42)),
                           (42,2187,Fraction(3**35,2**42))]:
        check(Fraction(3,2)**n/det==expected,"center density")
        print(f"{n}D center density squared {expected}")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="regenerate the atlas")
    parser.add_argument("--export",type=Path,help="write five explicit packing files")
    parser.add_argument("--all",action="store_true",help="export all 223 classes with --export")
    parser.add_argument("--motifs",action="store_true",help="also optimize the 118 canonical motif problems")
    args = parser.parse_args()
    data,g,j = lattice()
    dual,records,c,d,reps = shells(data,g,j,args.write)
    verify_switches(d)
    for dim,primitive in TYPES:
        for plane in reps:
            _,_,k = motif(dim,primitive,c,d,plane)
        print(f"{dim}D, {primitive} centers per primitive cell, 35 classes, {k:,} contacts per center")
    if args.export:
        export(args.export,g,records,c,d,reps,args.all)
    densities()
    if args.motifs:
        motif_bounds(records,dual,j)
    print("PASS")

if __name__=="__main__":
    main()
