#!/usr/bin/env node
'use strict';
// Exact standard-library replay. Input: sphere182_mw92_dual_data0_20261128.json,
// containing literal source-verified Shioda MW92 Gram G and J=47 G^(-1).
const fs=require('node:fs'),assert=require('node:assert/strict');
const data=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),n=92;
const gr=Buffer.from(data.G,'base64'),jr=Buffer.from(data.J,'base64');
assert.equal(gr.length,n*n);assert.equal(jr.length,3*n*n);
const from=(f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i*n+j))));
const G=from(i=>gr.readInt8(i)),J=from(i=>jr.readIntLE(3*i,3));
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0n),mul=(A,x)=>A.map(r=>dot(r,x));
function bareiss(A,pd=false){const a=A.map(r=>r.slice()); let p=1n,sign=1n;
 for(let i=0;i<a.length-1;i++){if(!a[i][i]){if(pd)throw Error('zero leading principal minor');const j=a.findIndex((r,j)=>j>i&&r[i]);if(j<0)return 0n;[a[i],a[j]]=[a[j],a[i]];sign=-sign;}
 const s=a[i][i];if(pd)assert(s>0n);
 for(let j=i+1;j<a.length;j++)for(let k=i+1;k<a.length;k++){
 const t=a[j][k]*s-a[j][i]*a[i][k];assert.equal(t%p,0n);a[j][k]=t/p;
 }p=s;
 }const out=sign*a.at(-1).at(-1);if(pd)assert(out>0n);return out;}
function minor(A,row,col){return A.filter((r,i)=>i!==row).map(r=>r.filter((_,i)=>i!==col));}
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 assert.equal(G[i][j],G[j][i]);assert.equal(J[i][j],J[j][i]);
 assert.equal(G[i].reduce((s,x,k)=>s+x*J[k][j],0n),i===j?47n:0n);}
assert.equal(bareiss(G,true),47n**14n);
const B=[[0,0,1,0,0,0,1,1,1,0,-1,0,1,2,0,-1,1,1,-2,0,0,0,-1,0,2,0,0,1,1,0,0,1,1,1,0,3,0,1,-1,3,-1,-1,-2,2,-1,0,-2,-1,1,0,0,-1,1,-1,-1,0,-1,-2,0,-1,-1,1,0,1,1,-1,1,-1,-1,1,-2,-1,-1,1,1,1,3,2,2,2,1,2,0,-2,1,-2,-2,0,-2,-1,-1,1],[-1,0,0,0,2,0,-1,-1,-1,1,1,0,-1,0,0,-1,0,1,1,0,0,-1,1,1,-1,0,1,-1,0,2,-1,0,-1,3,1,0,-2,0,1,-1,1,-2,0,-1,-1,2,1,1,1,0,1,0,-2,1,2,0,1,-1,0,1,-2,0,-3,1,0,1,1,0,0,0,1,-1,0,0,2,-1,-2,-1,1,0,0,0,1,2,1,0,0,0,-1,-1,0,-1],[1,1,-1,-1,0,1,1,0,0,1,-1,1,-1,0,0,-1,0,0,0,0,0,0,0,0,1,0,0,1,0,-2,1,2,0,0,-1,0,0,-2,1,0,-2,1,2,1,-1,-1,1,1,0,2,2,1,1,3,1,0,-1,0,-1,2,1,2,-1,-1,1,0,0,0,0,0,0,0,-1,-1,0,0,0,-1,0,-1,2,1,-2,1,-1,0,-1,0,-1,-1,0,1],[0,0,0,0,0,0,0,1,1,0,0,0,-1,0,1,1,-1,-1,0,1,1,1,0,-1,-2,0,0,1,-1,-1,0,1,1,-2,1,1,1,0,1,0,-1,2,0,1,1,-1,2,0,0,-2,0,-1,-2,-1,-1,-2,-2,3,1,0,1,0,0,0,-1,1,-2,2,0,1,1,3,0,-1,0,-1,1,0,-1,0,-1,0,0,0,-1,0,2,0,1,0,2,2],[-1,-1,1,1,-1,-1,-1,-1,-1,-1,0,-1,0,-2,-1,1,0,-1,0,0,-1,0,0,0,-2,0,0,0,0,0,-1,-2,-1,-1,1,-1,1,2,-2,-2,4,-3,-1,-3,1,1,-1,-1,0,1,0,1,-1,-2,0,2,2,1,0,0,-1,-2,2,-1,-1,0,0,0,0,-2,0,-1,1,1,-2,2,-1,-1,1,0,-1,-2,1,0,1,1,0,0,2,2,-1,-2]].map(r=>r.map(BigInt));
const roots=[[-7,-24,6,8,19,-11,-1,14,23,8,11,6,24,-21,9,1,2,5,-3,4,-4,-16,-14,10,5,-5,-1,9,18,-20,11,0,8,7,-1,-4,-2,1,9,-8,0,2,7,-4,4,12,7,6,-3,0,2,0,2,-5,-4,-1,1,2,-1,-2,2,4,0,-3,1,3,-3,-1,-3,1,0,-1,4,0,0,0,-1,-2,2,3,1,1,-1,2,1,1,0,2,2,-2,-2,-1],[0,-18,11,8,25,5,-2,13,12,-10,-6,2,30,-21,-5,2,3,17,2,-7,-9,-3,-5,2,-12,13,-2,17,15,0,-8,3,8,-2,-10,-4,0,-11,6,0,-1,1,12,-1,1,2,-3,-1,-2,-2,8,-2,3,1,2,-3,-2,5,1,3,-5,-3,-1,2,-5,-1,3,-2,4,1,-2,1,-4,-3,-2,-2,-2,-2,3,2,-2,1,2,0,-2,0,0,-2,0,1,3,-1]].map(r=>r.map(BigInt));
// This unit minor proves exact integer surjectivity onto all five heights.
assert.equal(bareiss(B.map(r=>[0,1,2,4,7].map(j=>r[j]))),-1n);
const K=B.map(r=>B.map(s=>dot(r,mul(J,s))));
const detK=bareiss(K,true),D=47n**9n*detK;
assert.equal(detK,89343838186n);assert.equal(D,99987411897915240196860662n);
const adj=K.map((r,i)=>r.map((_,j)=>((i+j)%2?-1n:1n)*bareiss(minor(K,j,i))));
for(let i=0;i<5;i++)for(let j=0;j<5;j++)
 assert.equal(K[i].reduce((s,x,k)=>s+x*adj[k][j],0n),i===j?detK:0n);
const label=Array.from({length:6},(_,i)=>Array.from({length:5},(_,j)=>i===j+1?1n:0n));
const sub=(a,b)=>a.map((x,j)=>x-b[j]),q=(a)=>47n*dot(a,mul(adj,a));
let beta=0n,pairs=[],maxes=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 const hd=sub(label[i],label[j]),loss=q(hd);
 assert(loss>0n&&loss<16n*detK); // ensures distinct cosets
 pairs.push([i,j,String(loss)]);
 if(loss>beta){beta=loss;maxes=[];}if(loss===beta)maxes.push([i,j]);
}
assert.equal(pairs.length,15);
assert.equal(beta,40567361027n);assert.deepEqual(maxes,[[1,4],[2,5]]);
const seenWorst=new Set();
for(const w of roots){
 assert.equal(dot(w,mul(G,w)),16n);
 const h=mul(B,w);
 const hit=maxes.find(([i,j])=>[sub(label[i],label[j]),sub(label[j],label[i])].some(z=>z.every((x,k)=>x===h[k]))); assert(hit); seenWorst.add(hit.join(','));
}
assert.equal(seenWorst.size,maxes.length);
// The parent has min^2 16 by Schuett--Shioda, Theorem 13.35.
// A same-layer difference is in the kernel; a different-layer difference
// is an ambient nonzero vector of norm >=16 losing q(height)/detK.
// Thus both max-label root witnesses attain squared minimum (16 detK-beta)/detK.
// Double of phase 1 cannot be any phase: each nonzero candidate difference
// lies entirely in the normal only if it belongs to the parent, impossible at <16.
for(const l of label){const h=sub(label[1].map(x=>2n*x),l);assert(q(h)>0n&&q(h)<16n*detK);}
const M=16n*detK-beta;
const oldD=115981425005060324321740800n, oldb=6417521n, oldden=14204400n;
const rnum=oldD*(M*oldden)**87n,rden=D*(detK*(16n*oldden-oldb))**87n;
const low=10702233817241n, grid=10n**13n, upper=10702233817242n;
assert(rnum*grid**2n>rden*low**2n);
assert(rnum*grid**2n<rden*upper**2n);
function fact(k){let f=1n;for(let j=2n;j<=k;j++)f*=j;return f;}
const f=10n**35n;
// 3.14159265358979323846264338327950288 < pi, verified below
const pi=314159265358979323846264338327950288n;
function gcd(a,b){while(b){const t=a%b;a=b;b=t;}return a<0n?-a:a;}
function plus([a,b],[c,d]){const p=a*d+b*c,q=b*d,g=gcd(p,q);return [p/g,q/g];}
function at(a,N){let out=[0n,1n];for(let i=0n;i<BigInt(N);i++)out=plus(out,[i%2n?-1n:1n,(2n*i+1n)*a**(2n*i+1n)]);return out;}
const [a,b]=at(5n,28),[c,d]=at(239n,15),[pn,pd]=plus([16n*a,b],[-4n*c,d]);
assert(pn*f>pd*pi);
const vnum=4n**44n*fact(44n)*pi**43n,vden=fact(88n)*f**43n;
const occnum=36n*M**87n*vnum**2n,occden=D*(4n*detK)**87n*vden**2n;
// Floor 2.807304451015927e-19 = 2807304451015927 * 10^(-34).
const fl=2807304451015927n,flDen=10n**34n;
assert(occnum*flDen**2n>=occden*fl**2n);
console.log(JSON.stringify({status:'PASS',min_squared:String(M)+'/'+detK,period_gram_det:String(D),motifs:6,nonlattice:true,relative_gain_percent:'7.02233817241...',floor:'2.807304451015927e-19',pair_norm_loss_numerators:pairs}));
