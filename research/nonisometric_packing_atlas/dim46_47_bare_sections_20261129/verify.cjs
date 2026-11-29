// node verify.cjs from this directory; all computations are exact.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const archivedGram = fs.readFileSync(__dirname+"/../dim47_p48m_20261129/verify.cjs","utf8");
const G = JSON.parse(archivedGram.match(/const Graw = (\[[\s\S]*?\]);/)[1]).map(row=>row.map(BigInt));
const burnside = require("../dim47_p48m_20261129/burnside-replay.json");
const M = 52416000n;
const abs=x=>x<0n?-x:x;
function determinant(B) {
  let A=B.map(r=>r.slice()), d=1n, sign=1n;
  for(let i=0;i<A.length-1;i++) {
    if(A[i][i]===0n) {
      const k=A.findIndex((r,j)=>j>i&&r[i]!==0n);
      if(k<0)return 0n;
      [A[i],A[k]]=[A[k],A[i]]; sign=-sign;
    }
    const v=A[i][i];
    for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++) {
      const x=v*A[j][k]-A[j][i]*A[i][k];
      assert.equal(x%d,0n); A[j][k]=x/d;
    }
    for(let j=i+1;j<A.length;j++)A[j][i]=0n;
    d=v;
  }
  return sign*A.at(-1).at(-1);
}
const e = j => Array.from({length:48},(_,i)=>i===j-1?1n:0n);
function verifySection(ns,pivs,contact,expected) {
  const U=ns.map(i=>pivs.map(j=>G[i-1][j-1])), D=determinant(U);
  assert.equal(abs(D),1n);
  const B=[];
  for(let j=1;j<=48;j++)if(!pivs.includes(j)) {
    const b=e(j);
    for(let k=0;k<pivs.length;k++) {
      b[pivs[k]-1]=-determinant(U.map((r,i)=>r.map((v,l)=>l===k?G[ns[i]-1][j-1]:v)))/D;
    }
    for(const i of ns)assert.equal(G[i-1].reduce((a,v,k)=>a+v*b[k],0n),0n);
    B.push(b);
  }
  const GB=B.map(b=>G.map(r=>r.reduce((a,x,j)=>a+x*b[j],0n)));
  assert.equal(determinant(B.map(b=>GB.map(g=>b.reduce((a,x,j)=>a+x*g[j],0n)))),expected);
  assert.equal(G[contact-1][contact-1],6n);
  for(const i of ns)assert.equal(G[i-1][contact-1],0n);
}
verifySection([1],[3],25,6n);
assert.deepEqual([G[11][11],G[11][16],G[16][16]],[6n,3n,6n]);
verifySection([12,17],[4,6],8,27n);

// From the spherical 11-design, solve the four 47D height counts exactly.
const moments47=[M,39312000n,84913920n,293932800n];
const nodes=[0n,1n,4n,9n], counts47=[];
for(const x of nodes) {
  let coeff=[1n], D=1n;
  for(const y of nodes)if(x!==y) {
    D*=x-y;
    coeff=[...coeff.map(v=>-y*v),0n].map((v,j)=>v+(coeff[j-1]??0n));
  }
  const V=coeff.reduce((a,v,j)=>a+v*(moments47[j]-2n*36n**BigInt(j)),0n);
  assert.equal(V%D,0n); counts47.push(V/D);
}
assert.deepEqual(counts47,[23766960n,25217568n,3357774n,73696n]);

// With D(A2(3)) = Z/9 g + Z/3 t, use norm numerator 2(a^2+3b^2)/9.
// Norms below are compared modulo 2, pairings modulo 1.
const elements=Array.from({length:27},(_,i)=>[i%9,Math.floor(i/9)]);
const normal=[...new Set(elements.flatMap(a=>elements.map(b=>[a,b])).filter(([a,b])=>
  (a[0]*a[0]+3*a[1]*a[1])%9===1 && (b[0]*b[0]+3*b[1]*b[1])%9===3 &&
  (a[0]*b[0]+3*a[1]*b[1])%9===0 &&
  new Set(elements.map(([x,y])=>[(x*a[0]+y*b[0])%9,(x*a[1]+y*b[1])%3].join(","))).size===27
).map(p=>p.flat().join(",")))].length;
assert.equal(normal,12);
const roots=[[1,0],[-1,0],[0,1],[0,-1],[1,-1],[-1,1]];
const lattIso=roots.flatMap(a=>roots.map(b=>[a,b])).filter(([[a,b],[c,d]])=>6*(a*c+b*d)+3*(a*d+b*c)===3);
assert.equal(lattIso.length,12);
assert(lattIso.every(([[a,b],[c,d]])=>Math.abs(a*d-b*c)===1));
// Faithfulness: columns of U^{-T}-I in 3 Z^2 force identity for these entries.
assert.equal(lattIso.filter(([[a,b],[c,d]])=>{const s=a*d-b*c;return (s*d-1)%3===0&&(-s*c)%3===0&&(-s*b)%3===0&&(s*a-1)%3===0;}).length,1);

const heights=[1n,3n,4n,7n,9n];
assert.deepEqual([...new Set(Array.from({length:49},(_,i)=>[i%7-3,Math.floor(i/7)-3]).filter(([a,b])=>Math.abs(a-b)<=3).map(([a,b])=>a*a-a*b+b*b))].sort((a,b)=>a-b),[0,1,3,4,7,9]);
let coeff=[1n], D=1n;
for(const q of heights) {
  D*=q; coeff=[...coeff.map(v=>q*v),0n].map((v,j)=>v-(coeff[j-1]??0n));
}
let bigD=1n;
for(let i=0n;i<5n;i++)bigD*=24n+i;
let fac=1n,rising=1n,sum=0n;
for(let i=0;i<coeff.length;i++) {
  const j=BigInt(i); if(i){fac*=j;rising*=23n+j;}
  sum+=coeff[i]*(M*27n**j*fac*(bigD/rising)-6n*27n**j*bigD);
}
assert.equal(sum%(bigD*D),0n);
const contacts46=sum/(bigD*D);
assert.equal(contacts46,12309600n);

const num47=M+burnside.positive.reduce((s,r)=>s+BigInt(r.classSize)*BigInt(r.fixed6),0n);
assert.equal(burnside.groupOrder,1200);
assert.equal(num47%1200n,0n); assert.equal(num47/1200n,43792n);
const planes=M*(counts47[3]/2n)/12n;
assert.equal(planes,160952064000n);
assert.equal(planes/600n,268253440n);
console.log(JSON.stringify({det47:6,det46:27,contacts47:Number(counts47[0]),contacts46:Number(contacts46),exact47:Number(num47/1200n),lower46:Number(planes/600n)}));
