"use strict";

// The grid and its horizontal lattice are specified by fourteen 22-bit masks.
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
const {n, bad, counts, unsigned, span, q, mul, inv, add, atan} = require("./tags.cjs");
const w = require("./witness.json");
assert.deepEqual(w.pivots, Array.from({length:n}, (_,i)=>i));
const {subspace:S,horizontal:A,vertical:B}=w;
assert.deepEqual([S.length,A.length,B.length],[10,2,2]);
const masks=[...S,...A,...B];
assert(masks.every(v=>Number.isSafeInteger(v) && 0<v && v<1<<n));
span(masks);
const H=span(S), U=span(A).slice(1), V=span(B).slice(1);
for(const x of H) {
    assert(!bad.has(x));
    assert.equal(q(BigInt(mul(x,inv))),0);
    for(const y of [...U,...V]) assert(!bad.has(x^y));
}

// At (sqrt(2) i, sqrt(2) j) use the horizontal fiber with label
// i mod 3 in [0,A0,A1] plus j mod 3 in [0,B0,B1].
const hv=(i,j)=>[0,...A][(i%3+3)%3]^[0,...B][(j%3+3)%3];
const allowed=new Set([...U,...V]);
let checks=0;
for(let x=0;x<3;x++) for(let y=0;y<3;y++)
for(let i=-2;i<=2;i++) for(let j=-2;j<=2;j++) {
    const tail=2*(i*i+j*j);
    if(!tail || tail>=16) continue;
    const d=hv(x,y)^hv(x+i,y+j);
    assert(d && (allowed.has(d)?14:12)+tail>=16);
    checks++;
}
// Doubling a site at (1,0) lands in tag zero over (2,0), a missing site.
assert(!H.includes(hv(2,0)));
assert.equal(26+22-S.length,38);
assert.equal(66-38-1,27);

const fac=Array.from({length:33},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b);
function bound(l) {
    const [a,b]=add(atan(5n,52+l,16n),atan(239n,53-l,-4n));
    return 2n**27n*a**33n*10n**33n/(fac*b**33n);
}
const d=bound(0);
assert.equal(d,bound(1));
const floor=d.toString().replace(/^(.)/,"$1.")+"e-"+(34-d.toString().length);
// Compare with the exact previous area per point (3 sqrt(3)+2 sqrt(7))/4.
const c=10n**16n,r=17320508075688772n,s=26457513110645905n;
for(const [x,k] of [[r,3n],[s,7n]]) assert(x*x<k*c*c && (x+1n)**2n>k*c*c);
const gain=t=>(3n*(r+t)+2n*(s+t)-8n*c)*100n*10n**12n/(8n*c);
assert(gain(0n)>0n && gain(0n)===gain(1n));
const report={status:"PASS",dimension:66,kind:"explicit nonlattice periodic",
    minimum_squared:16,motif_size:9,tag_rank:n,height12_tests:counts,
    unsigned_height12:unsigned,forbidden_tags:bad.size,subspace_size:H.length,
    safe_neighbor_cosets:allowed.size,grid_checks:checks,center_density:"2^27",
    center_density_squared:(2n**54n).toString(),occupied_density_floor:floor,
    gain_over_rhombus_percent_floor:Number(gain(0n))/1e12};
const out=JSON.stringify(report,null,2)+"\n";
if(process.argv.includes("--write")) fs.writeFileSync(path.join(__dirname,"results.json"),out);
process.stdout.write(out);
