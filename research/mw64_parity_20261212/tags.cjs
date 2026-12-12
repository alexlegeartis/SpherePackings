"use strict";

// Common finite certificate for the MW64 parity quotient.
const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");
const assert = require("node:assert/strict");
const vm = require("node:vm");
const file = path.join(__dirname, "../mw64_jet_parity_20261204/verify.cjs");
const src = fs.readFileSync(file);
assert.equal(crypto.createHash("sha1").update("blob " + src.length + "\0").update(src).digest("hex"),
    "156290c425c5e1987c339b89080ccbffb7931328");
const entry = " return {check};";
assert.equal(src.toString().split(entry).length, 2);
const extended = src.toString().replace(entry, " return {check,complementDist,inner};");
const parent = {exports:{}};
vm.runInNewContext(extended + `
module.exports.more = {F,P,verifyPoint,bareiss:A.bareiss,atlas:atlas12or14()};
`, {module:parent, console:{log(){}}}, {filename:file});
const {result, G, pts, more:{F,P,verifyPoint,atlas}} = parent.exports;
assert(result.pass && result.ambientGramMod2Rank === 22);
const n = 22;

function mul(v, rows) {
    let y = 0;
    while (v) {
        const i = 31 - Math.clz32(v);
        y ^= rows[i];
        v ^= 1 << i;
    }
    return y;
}
const rowMask = row => row.slice(0,n).reduce((x,a,i)=>x | ((a&1)<<i),0);
const gram = Array.from(G, rowMask);
const base = gram.slice(0,n), inv = Array.from({length:n},(_,i)=>1<<i);
for (let i=0; i<n; i++) {
    const t = base.findIndex((x,j)=>j>=i && (x>>i&1));
    assert(t>=i);
    for(const a of [base,inv]) [a[i],a[t]]=[a[t],a[i]];
    for(let j=0; j<n; j++) if(j!==i && (base[j]>>i&1)) {
        base[j]^=base[i];
        inv[j]^=inv[i];
    }
}
for(let i=0;i<n;i++) assert.equal(base[i],1<<i);
function q(v) {
    let s=0;
    for(let i=0; i<64; i++) if(v>>BigInt(i)&1n) {
        s += G[i][i]/2;
        for(let j=0; j<i; j++) if(v>>BigInt(j)&1n) s+=G[i][j];
    }
    return s&1;
}
// These 42 vectors span the kernel in M/2M. Check that the entire
// kernel is radical and that the even-lattice quadratic form descends.
for(let i=n; i<64; i++) {
    const u = mul(gram[i],inv);
    for(let j=0; j<64; j++) {
        let v=G[i][j];
        for(let k=0; k<n; k++) if(u>>k&1) v+=G[k][j];
        assert.equal(v&1,0);
    }
    assert.equal(q(BigInt(u)^(1n<<BigInt(i))),0);
}

function tag({x,y}) {
    verifyPoint(x,y,12);
    let v=0;
    for(let i=0; i<n; i++) {
        const b=pts[i], t=P.sum([x,y],[b.x,b.y]);
        // Equal x coordinates on this curve mean equal or opposite
        // points. Both pairings in that case are even.
        if(t===null) continue;
        assert.equal(t.h&1,0);
        v|=(((24-t.h)/2)&1)<<i;
    }
    return v;
}
const {mul:fm, pow, sq, rt, exp} = F;
const eta=exp[93], omega=exp[341];
assert(eta!==1 && pow(eta,11)===1 && omega!==1 && pow(omega,3)===1);
function scale({x,y}) {
    return {x:x.map((c,i)=>fm(c,fm(omega,pow(eta,i)))),
            y:y.map((c,i)=>fm(c,pow(eta,i)))};
}
function atOne(poly) {
    let s=[];
    for(let i=poly.length-1;i>=0;i--) s=P.add(P.mp(s,[1,1]),[poly[i]]);
    return s;
}
function translate({x,y}) {
    let d=[omega];
    for(let j=1;j<=16;j*=2) d=P.add(d,P.mono(j));
    return {x:atOne(x), y:P.add(atOne(y),d)};
}
const image=[];
for(let i=0;i<n;i++) {
    assert.equal(tag(pts[i]),gram[i]);
    assert.equal(tag(translate(pts[i])),gram[i]);
    image.push(tag(scale(pts[i])));
}
const rot=inv.map(u=>mul(u,image));
for(let i=0;i<n;i++) {
    let v=1<<i;
    for(let r=0;r<33;r++) v=mul(v,rot);
    assert.equal(v,1<<i);
}
// GF(2)-span of the powers of eta. Conjugates of translation by 1
// generate all translations up to sign, invisible in the tags.
const allShifts=new Set([0]);
for(let j=0;j<11;j++) for(const c of [...allShifts]) allShifts.add(c^pow(eta,j));
assert.equal(allShifts.size,1024);

const artin = new Int16Array(1024).fill(-1);
for(let j=0;j<1024;j++) artin[sq[j]^j]=j;
function recover(a,b) {
    assert.equal(a[0],0);
    const x=Array(13).fill(0);
    for(let j=0;j<=6;j++) x[2*j]=sq[a[j+1]];
    for(let j=1;j<=9;j+=2) x[j]=b[j];
    const rhs=P.add(P.mp(P.sp(x),x),P.mono(33)), y=Array(19).fill(0);
    for(let j=rhs.length-1;j>0;j--) if(rhs[j]) {
        assert.equal(j%2,0);
        y[j/2]=rt[rhs[j]];
        rhs[j/2]^=y[j/2];
    }
    y[0]=artin[rhs[0]];
    assert(y[0]>=0);
    return {x,y};
}
const counts=[0,0,0,0], bad=new Set();
let unsigned=0;
for(let e=0;e<31;e++) {
    const a=exp[e];
    for(let c=0;c<1024;c++) {
        const {cmp,rank}=atlas.complementDist(a,c);
        for(const z of cmp) for(const [aa,bb] of atlas.inner(a,c,z,false,false,counts)) {
            const point=recover(aa,bb);
            let u=tag(point);
            assert.equal(tag(scale(point)),mul(u,rot));
            for(let k=0;k<33;k++) {
                bad.add(u);
                unsigned+=2**rank;
                u=mul(u,rot);
            }
        }
    }
}
assert.deepEqual(counts,[63457,253828,9408,5292]);
assert.equal(unsigned,44706816);
assert.equal(bad.size,43659);

function span(rows) {
    let u=[0];
    for(const v of rows) u.push(...u.map(x=>x^v));
    assert.equal(new Set(u).size,u.length);
    return u;
}
function gcd(a,b){while(b) [a,b]=[b,a%b];return a<0n?-a:a;}
function add([x,y],[z,w]) {
    const a=x*w+y*z,b=y*w,g=gcd(a,b);
    return [a/g,b/g];
}
function atan(x,k,c) {
    let s=[0n,1n];
    for(let i=0;i<k;i++) s=add(s,[c*(-1n)**BigInt(i),(2n*BigInt(i)+1n)*x**BigInt(2*i+1)]);
    return s;
}
const {qRelation, multiple, coefficients}=require('./spanning.json');
function row(x) {
    assert(x.length===64 && x.every(Number.isSafeInteger));
    return x.map(BigInt);
}
const dot=(x,y)=>x.reduce((s,u,i)=>s+u*BigInt(y[i]),0n);
const d=BigInt(result.ambientOddIndex);
const a=row(qRelation);
const Q=pts[1];
const Qx=Q.x.map(t=>F.mul(t,F.exp[341]));
assert.equal(F.exp[341],237);
verifyPoint(Qx,Q.y,12);
// The additional point (omega x_1,y_1) has order d modulo the
// literal span. It therefore completes that span to all of M.
for(let i=0;i<64;i++) {
    const z=P.sum([Qx,Q.y],[pts[i].x,pts[i].y]);
    assert(z && !(z.h&1));
    assert.equal(dot(a,G[i]),d*BigInt((24-z.h)/2));
}
assert.equal(a.reduce(gcd,d),1n);

// The vector with numerator shortest and denominator d belongs to
// every preimage, as its 22-bit tag is zero.
assert(Number.isSafeInteger(multiple));
const shortest=row(coefficients).map((u,i)=>d*u+BigInt(multiple)*a[i]);
const pairings=G.map(r=>dot(shortest,r));
assert.equal(dot(shortest,pairings),16n*d*d);
for(const v of pairings) assert.equal(v%(2n*d),0n);

module.exports={row,dot,d,a,shortest,n, G, pts, P, F, result, bareiss:parent.exports.more.bareiss,
    bad, counts, unsigned, span, q, gram, mul, inv, gcd, add, atan};
