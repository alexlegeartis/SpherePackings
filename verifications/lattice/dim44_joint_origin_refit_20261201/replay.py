"""Exact 44-dimensional lattice-only replay, with inherited frozen plane signs."""
import argparse, hashlib, json
from itertools import combinations
from math import comb, factorial
from pathlib import Path
from zipfile import ZipFile
from flint import arb, ctx, fmpq as Q, fmpq_poly as P, fmpq_mat as M

HERE=Path(__file__).parent
ARCHIVE='bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6'
PARENT='53d4bbfd41d78056626247c9c761202d5630deb20ee67049ae3969769d1a77e2'
KERNEL='e1de9d555489d3fc7ce09ef5e471e85f560dac4af22294c0ea35fb3f197c9d23'
BOUND='0.000001766747711062686'
def check_positive_ray(p,start):
    x=Q(start)
    assert p(x)>0 and p.leading_coefficient()>0
    roots=p.complex_roots()
    assert sum(m for _,m in roots)==p.degree()
    assert all(m%2==0 or not z.imag.contains(0) or z.real<arb(x) for z,m in roots)
def transforms(d):
    # Independent normalized generalized Laguerre recurrence.
    # (k+22)Lhat_{k+1}=(2k+22-x)Lhat_k-k Lhat_{k-1}.
    basis=[P([1]),P([1,Q(-1,22)])]
    for k in range(1,len(d)-1):
        basis.append((P([2*k+22,-1])*basis[-1]-k*basis[-2])/Q(k+22))
    assert len(basis)==len(d) and all(f(0)==1 for f in basis)
    return (sum((x*f for x,f in zip(d,basis)),P([0])),
            sum(((-1)**k*x*f for k,(x,f) in enumerate(zip(d,basis))),P([0])))
def check_compact(p,tau,rad,R):
    order=4;pp=[p];gg=[rad]
    for _ in range(order+1):
        pp.append(tau*(pp[-1].derivative()-pp[-1]/2))
        gg.append(gg[-1].derivative())
    stack=[(1+(R-1)*Q(j,32),1+(R-1)*Q(j+1,32),0) for j in range(32)]
    seen=0
    while stack:
        l,r,depth=stack.pop()
        assert depth<=55
        seen+=1
        e=(-arb(tau*l)/2).exp(); h=r-l; m=(l+r)/2
        a=[(arb(pp[i](tau*l))*e+arb(gg[i](l)))*arb(h**i/factorial(i)) for i in range(order+1)]
        x=P([m,h/2])
        dp=pp[-1](tau*x); dg=gg[-1](x)
        rem=(e*arb(sum(map(abs,dp.coeffs()),Q(0)))+arb(sum(map(abs,dg.coeffs()),Q(0))))*arb(h**(order+1)/factorial(order+1))
        if all(sum((a[i]*arb(Q(comb(j,i),comb(order,i))) for i in range(j+1)),arb(0))+rem<=0 for j in range(order+1)):
            continue
        assert arb(p(tau*m))*(-arb(tau*m)/2).exp()+arb(rad(m))<0
        stack.extend([(l,m,depth+1),(m,r,depth+1)])
    return seen

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('parent_zip',type=Path);path=ap.parse_args().parent_zip
    assert __debug__ and hashlib.sha256(path.read_bytes()).hexdigest()==ARCHIVE
    with ZipFile(path) as a:
        rawp=a.read('p/dfx44a.json');rawk=a.read('p/dfx44a-kernel.json')
        benchmark=json.loads(a.read('BOUNDS.json'))['44']['upper']
    assert hashlib.sha256(rawp).hexdigest()==PARENT and hashlib.sha256(rawk).hexdigest()==KERNEL
    parent=json.loads(rawp); k=json.loads(rawk); w=json.loads((HERE/'witness.json').read_bytes())
    ctx.prec=512
    assert parent['n']==k['n']==44 and not parent.get('dual_gap')
    assert parent['kernels'][0]['source_sha']==KERNEL and len(parent['kernels'])==1
    assert not k.get('angular_debit') and k['co']==['1']*10 and Q(k['q'])==10
    R=Q(k['radius']);tau=Q(parent['tau']);alpha=Q(w['alpha'])
    assert R==Q(8,5) and tau==44 and alpha>0 and parent['kernels'][0]['dilation']=='1'
    blocks=[M([[Q(x) for x in row] for row in b]) for b in k['B']]
    for b in blocks:
        assert b==b.transpose()
        for m in range(1,4):
            assert all(M([[b[i,j] for j in V] for i in V]).det()>=0 for V in combinations(range(3),m))
    B0=blocks[0];Bsum=sum(blocks,M(3,3));assert B0.det()>0
    z=list(map(Q,w['z']));d=list(map(Q,w['d']));x=M(3,1,z);coef=B0.solve(x)
    assert B0*coef==x
    allowance=(x.transpose()*coef)[0,0]/alpha
    p,four=transforms(d)
    assert four(0)==sum((-1)**i*Q(t) for i,t in enumerate(parent['d']))
    check_positive_ray(four,Q(0));check_positive_ray(-p,tau*R)
    h=[P([R/(R-1),-Q(1)/(R-1)])**j/Q(10) for j in k['powers']]
    rad=2*(sum((a*b for a,b in zip(z,h)),P([0]))+alpha*sum((h[i]*Bsum[i,j]*h[j] for i in range(3) for j in range(3)),P([0])))
    nodes=check_compact(p,tau,rad,R)
    exact=(tau/8)**22/Q(factorial(22))*(p(0)+allowance)/four(0)
    assert exact==Q(w['density_upper']) and exact<Q('1766749711062686/1000000000000000000000')<Q(benchmark)
    print('PASS 44D lattice-only refit; compact subdivisions:',nodes)
    print('Strict upper <',BOUND)
if __name__=='__main__':main()
