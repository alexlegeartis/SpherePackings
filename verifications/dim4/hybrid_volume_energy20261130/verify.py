#!/usr/bin/env python3
"""Exact arithmetic for the rank-four volume/energy composition extension.

Usage: python verify.py PRIOR_PACKAGE_DIRECTORY
PRIOR_PACKAGE_DIRECTORY is verifications/dim4/refinement_energy20261115 in
SpherePackings. This checks arithmetic and the v12 hole-polynomial sign. The
already-certified parent energy package and v12 geometric volume floors are
separate prerequisites (their complete external certificate trees are not rerun).
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys


def read_blob(path, blob):
    b = path.read_bytes()
    header = f"blob {len(b)}\0".encode()
    assert hashlib.sha1(header+b).hexdigest() == blob, path
    return json.loads(b)


def add(a, b):
    return [(a[i] if i<len(a) else 0) + (b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]


def scale(a, k):
    return [x*k for x in a]


def mul(a, b):
    o = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            o[i+j] += x*y
    return o


def atanz(z):
    lo = sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(20))
    return lo, lo+z**41/41


def decimal(v, digits=26):
    z = v.numerator*10**digits//v.denominator
    return f"{z//10**digits}.{z%10**digits:0{digits}d}"


assert __debug__ and len(sys.argv) in (1, 2)
d = (Path(sys.argv[1]) if len(sys.argv) == 2 else
     Path(__file__).resolve().parents[1] / "refinement_energy20261115")
base = read_blob(d/"certificate.json", "00c8b386371d764ff5dd1701008fc5b8775a3286")
data = read_blob(d/"polynomials.json", "6090c55b2acef0805ed57fd38d08f10f697a1b90")
gram = read_blob(d/"gram_credits.json", "bc9fbffa7c0514ef55eedca06ab49b58af7b1b8b")
census = read_blob(d/"vendor/D4/data/census_floors.json",
                   "77e186e9de36d680a03b9db3e8395d85ae5c1945")
pp1, pp5 = (list(map(Q, data[j]["coefficients"])) for j in ("1","5"))
old = Q(base["exact_density_upper_bound"])
floors = {}
for row in census["profile"]:
    n,j = row["N"], row["first_radius"]
    p = pp1 if j==1 else pp5
    assert (n,j) not in floors
    floors[n,j] = Q(row["new_floor"])+max(Q(0), n*n*p[0]-n*sum(p))
assert set(floors) == ({(0,1)} | {(n,j) for n in range(1,25) for j in range(1,6)}
                       | {(25,4),(25,5),(26,5)})
assert len(floors) == 124
binding = (24,1)
beta = floors[binding]
assert Q(census["graph_saving"]) == Q(3,8000000)
assert Q(census["exact_raw_objective"])-beta/8-Q(census["graph_saving"]) == old
assert Q(base["strict_density_upper_bound"]) == Q("0.629520189662")

# Weighted hole polynomial from v12 Proposition 32.
h = [Q(39954677,453230000000), Q(41,89653), Q(29,33806), Q(17,14206),
     Q(95,98183), Q(52,86257)]
u = [[Q(1)],[Q(0),Q(2)]]
for k in range(2,6):
    u.append(add(mul([0,2],u[-1]),scale(u[-2],-1)))
P = []
for k,hk in enumerate(h):
    P = add(P,scale(u[k],hk/(k+1)))
endpoint = Q(614039,10**6)
A = [Q(j,10**8) for j in (26327,59724,112736)]
B = [Q(j,10**8) for j in (260109,4473253,5671392)]
R = add(scale(P,-1),scale(add(mul([1,1],mul(A,A)),
                            mul([endpoint,-1],mul(B,B))),-1))
assert R[0] > sum(abs(x) for x in R[1:])
d2 = (2*Q(501473,500000))**2
assert 4 <= d2 < 6 and (d2+2)**2/(24*d2) < endpoint**2

credits = {row["degree"]:Q(row["beta"]) for row in gram["1"]}
assert set(credits) == {5,6,7,8,9}
assert all(pp1[k]+credits.get(k,Q(0)) >= 0 for k in range(1,len(pp1)))
residue = [pp1[k]+credits.get(k,Q(0)) for k in range(1,6)]
assert all(x>0 for x in residue)
H = (24*h[0])**2/sum(p*p/a for p,a in zip(h[1:],residue))
energy_gap = Q(171,2000000000000)
assert H > energy_gap
gap,k = min((v-beta,k) for k,v in floors.items() if k!=binding)
assert k == (26,5) and gap > Q(9297,10**10) > energy_gap

# The geometric inputs are stated in v12 Prop.41 and Theorem 34:
# C0-P0 < 3.2539 for M=24 and a lower local floor from 3.3274 for all counts.
at5_l,at5_h = atanz(Q(1,5))
at239_l,at239_h = atanz(Q(1,239))
pi_l,pi_h = 16*at5_l-4*at239_h,16*at5_h-4*at239_l
vl, vb, vm = Q(77759,10000),Q(39247,5000),Q(7839,1000)
assert 9*pi_l*pi_l/8-Q(33274,10000) > vl
assert 9*pi_l*pi_l/8-Q(32539,10000) > vb
lam = energy_gap/(vb-vl)
assert lam == Q(57,49000000000)
decrease = lam*(vb-vm)/8
assert decrease == Q(741,490000000000000)
upper = old-decrease
assert pi_h*pi_h/(2*vm) < upper < Q("0.629520189660")
assert upper < old < Q("0.629520189662")
print("124 census rows PASS; unique binding", binding, "runner-up", k)
print("Hole energy >=", decimal(H), "; reserved", energy_gap, "; lambda", lam)
print("Decrease =", decrease, "; exact upper =", upper)
print("Exact upper (truncated display) =", decimal(upper))
print("Strict quoted bound 0.629520189660; dependencies unchanged/attributed.")
