"use strict";

const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const file = path.join(__dirname, "../mw64_jet_parity_20261204/verify.cjs");
const src = fs.readFileSync(file);
assert.equal(crypto.createHash("sha1").update("blob " + src.length + "\0").update(src).digest("hex"),
    "156290c425c5e1987c339b89080ccbffb7931328");
const check = {exports:{}};
vm.runInNewContext(src.toString() + `
module.exports.finePair = (28-hDiff(v,w))/2;
`, {module:check, console:{log(){}}}, {filename:file});
const {result,pts,finePair} = check.exports;
assert(result.pass && result.minimum === 16 && result.gramDetPowerOf2 === 76);
assert(result.tagRank === 10 && result.kernelRestrictedRank === 2);
assert(result.radicalQZero && result.anisotropicPair.every(x => x === 1));
assert.equal(finePair,-7); // parent verifies v,w on the curve, of height 14 in ker F
assert(pts[0].F && pts[1].F && pts[0].F !== pts[1].F);

// Arithmetic in Q(sqrt(3),sqrt(7)), in basis 1, sqrt(3), sqrt(7), sqrt(21).
const rt = [1n,3n,7n,21n], E=(a=0,b=0,c=0,d=0)=>[a,b,c,d].map(BigInt);
const add=(a,b)=>a.map((v,i)=>v+b[i]), sc=(a,k)=>a.map(v=>v*BigInt(k));
const sub=(a,b)=>add(a,sc(b,-1));
function mul(a,b){
    const c=E();
    for(let i=0;i<4;i++) for(let j=0;j<4;j++) c[i^j]+=a[i]*b[j]*rt[i&j];
    return c;
}
function isqrt(a){
    assert(a>=0n);
    if(!a)return 0n;
    let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));
    while(true){let y=(x+a/x)/2n;if(y>=x)return x;x=y;}
}
const W=10n**70n;
const rl=rt.map(s=>isqrt(s*W*W));
const ru=rl.map((s,i)=>i?s+1n:s);
function enclosure(a){
    return [a.reduce((s,v,i)=>s+v*(v>=0n?rl[i]:ru[i]),0n),
            a.reduce((s,v,i)=>s+v*(v>=0n?ru[i]:rl[i]),0n)];
}
function nonnegative(x){
    if(x.every(a=>a===0n))return true;
    return enclosure(x)[0]>0n;
}
const plus=(a,b)=>a.map((v,i)=>add(v,b[i])), times=(a,i)=>a.map(v=>sc(v,i));
const minus=(a,b)=>plus(a,times(b,-1));
const norm=a=>a.reduce((s,v)=>add(s,mul(v,v)),E());

// Physical metric is Euclidean divided by 8 on these displayed coordinates.
const a=[E(0,2,2), E()], b=[E(0,-1,1), E(5,0,0,1)];
const p=[[E(),E()],[E(),E(4)],[E(0,2),E(-2)],[E(0,2),E(2)]];
const cov8=mul(a[0],b[1]);
assert.deepEqual(cov8,E(0,24,16));
const area4=E(0,3,2); // effective area per site is area4/4
assert.deepEqual(cov8,sc(area4,8));
assert(nonnegative(sub(E(0,0,4),area4))); // area4/4 < sqrt(7)

// Far-cell cull: the maximum fine-site coordinate spans are 2 sqrt(3) and 6.
assert(nonnegative(sub(b[0],E())));
const farY=sub(sc(b[1],2),E(6));
const farX=sub(sub(sc(a[0],2),b[0]),E(0,2));
for(const f of [farY,farX]) assert(nonnegative(f)&&nonnegative(sub(mul(f,f),E(128))));

let internal=0, external=0, internalTight=0, externalTight=0;
for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++){
    const shift=plus(times(a,i),times(b,j));
    for(let u=0;u<4;u++)for(let v=0;v<4;v++){
        if(!i&&!j&&u===v)continue;
        const q=norm(plus(shift,minus(p[u],p[v])));
        const local=!i&&!j, excess=sub(q,E(local?16:32));
        assert(nonnegative(excess));
        const tight=excess.every(a=>a===0n);
        if(local){ internal++; internalTight+=tight; }
        else { external++; externalTight+=tight; }
    }
}
assert.deepEqual([internal,external,internalTight,externalTight],[12,128,10,14]);

// The center set cannot be a lattice: doubling the second site gives
// normal position (0,8), which has no site at all. Far cells cannot
// meet it since they have vertical-free displacement from p[0] > sqrt(128)>8.
for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(const r of p){
    const d=minus(plus(r,plus(times(a,i),times(b,j))),[E(),E(8)]);
    assert(d.flat().some(t=>t!==0n));
}

// Occupied density and gain with outward rational arithmetic.
function gcd(a,b){while(b) [a,b]=[b,a%b];return a<0n?-a:a;}
function frac(a,b){const g=gcd(a,b);return [a/g,b/g];}
function fadd([a,b],[c,d]){return frac(a*d+c*b,b*d);}
function arctan(k,len){
    let s=[0n,1n];
    for(let i=0;i<len;i++) s=fadd(s,[(-1n)**BigInt(i),(2n*BigInt(i)+1n)*k**BigInt(2*i+1)]);
    return s;
}
function scale([a,b],k){return [k*a,b];}
const piLow=fadd(scale(arctan(5n,52),16n),scale(arctan(239n,53),-4n));
const piHigh=fadd(scale(arctan(5n,53),16n),scale(arctan(239n,52),-4n));
const fact=Array.from({length:33},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b);
const [aLo,aHi]=enclosure(area4);
function denFloor([piN,piD],aBound){
    return 2n**30n*W*piN**33n*10n**33n/(aBound*fact*piD**33n);
}
const f=denFloor(piLow,aHi);
assert.equal(f,denFloor(piHigh,aLo));
const ds=f.toString(), floor=ds[0]+"."+ds.slice(1)+"e-"+(34-ds.length);
const R=10n**12n;
const gainLo=(4n*rl[2]-aHi)*100n*R/aHi;
const gainHi=(4n*ru[2]-aLo)*100n*R/aLo;
assert(gainLo>0n && gainLo===gainHi);
const deltaPercent=100n*R*(8n*rl[1]-aHi)/aHi;
const cutoff=10n**32n;
const qlo=(2n**60n*W**2n*cutoff)/(aHi**2n);
console.log(JSON.stringify({status:"PASS", dimension:66, kind:"explicit nonlattice periodic",
    minimum_squared:16, motif_size:16, center_density:"2^30/(3*sqrt(3)+2*sqrt(7))",
    center_density_squared_lower:qlo.toString()+"/"+cutoff.toString(),
    occupied_density_floor:floor,
    gain_percent_floor:Number(gainLo)/1e12, gain_over_gamma72_floor:Number(deltaPercent)/1e12,
    coarse_basis_indices:[0,1], intra_cell_checks:internal, near_intercell_checks:external,
    tight_intra_cell_pairs_directed:internalTight, tight_near_intercell_pairs_directed:externalTight},null,2));
