function strengthen(census,assembly,endpoint) {
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<=0n)throw Error('bad denominator');const g=gcd(n,d);return [n/g,d/g]};
const F=s=>R(...s.split('/'));
const add=([a,b],[c,d])=>R(a*d+c*b,b*d);
const neg=([a,b])=>[-a,b];
const sub=(a,b)=>add(a,neg(b));
const mul=([a,b],[c,d])=>R(a*c,b*d);
const div=([a,b],[c,d])=>R(a*d,b*c);
const lt=(a,b)=>sub(a,b)[0]<0n;
const max=(a,b)=>lt(a,b)?b:a;
const C=x=>x*(x-1)/2;
const t=R(127,250),h=R(20161,20000);
const qmax=mul(mul(t,add(t,R(1))),mul(add(t,R(3,5)),add(t,R(3,5))));
if(!lt(sub(R(1),div(R(1),mul(R(2),mul(h,h)))),t))throw Error('t maximum');
function em(m) {
 const [n,d]=div(mul(R(m,2),sub(mul(R(103,200),R(m)),R(128,25))),qmax);
 return n<=0n?0:Number((n+d-1n)/d);
}
const L=census.weights.map(F);
if(L.some(x=>x[0]<0n))throw Error('negative graph weight');
const den=3n*L.reduce((a,[,b])=>a/gcd(a,b)*b,1n);
const [mark,mixed,wedge,tri]=L.map(([a,b])=>a*(den/b));
const local=Array.from({length:22},(_,d)=>{
 const q=Math.floor(d/5),r=d%5,f=(5-r)*C(q)+r*C(q+1);
 return (wedge-mark)*BigInt(C(d))+(mark+tri)*BigInt(f)/3n;
});
let best=null, arg=[];
for(let E=em(22);E<=231;E++){
  const z=2*E+1;
  let A=Array(22*z).fill(null);A[21*z]=0n;
  for(let k=1;k<=22;k++){
    const cap=Math.min(2*E,E-em(22-k)+C(k));
    const B=Array(22*z).fill(null);
    for(let a=0;a<=21;a++)for(let s=0;s<z;s++)if(A[a*z+s]!==null)
      for(let d=0;d<=a;d++){
        if(s+d>cap||s+d+(22-k)*d<2*E) continue;
        const j=d*z+s+d,v=A[a*z+s]+local[d];
        if(B[j]===null||v<B[j]) B[j]=v;
      }
    A=B;
  }
  const root=mark*BigInt(20*E-696)+mixed*BigInt(E-38);
  for(let d=0;d<=21;d++)if(A[d*z+2*E]!==null){
    const v=root+A[d*z+2*E];
    if(best===null||v<best){best=v;arg=[E];}
    else if(v===best&&!arg.includes(E))arg.push(E);
  }
}
const previous=F(endpoint.minimum_credit);
const oldProfile=R(mark*252n+mixed*23n+wedge*285n+tri*13n,den);
if(lt(previous,oldProfile)||lt(oldProfile,previous))throw Error('endpoint convention');
const improvement=sub(R(best,den),previous), claimed=R(259,100000000);
if(lt(improvement,claimed))throw Error('credit');
const p=assembly.prefix25.map(F), old=F(census.new_credit);
if (sub(F(endpoint.old_credit),old)[0]!==0n) throw Error('v36/v32 paid credit');
const projected=sub(p[22],sub(R(best,den),old));
if(!lt(p.filter((_,i)=>i!==22).reduce(max),projected))throw Error('prefix winner');
const branch=F(assembly.branches['M=26']['compact prefix']);
const target=sub(branch,sub(R(best,den),old));
let runner=R(0);
for(const [caseName,b] of Object.entries(assembly.branches))for(const [k,s] of Object.entries(b))
 if(!(caseName==='M=26'&& k==='compact prefix')) runner=max(runner,F(s));
if(!lt(runner,target))throw Error('branch winner');
const piHi=R(355,113),kHi=div(mul(piHi,piHi),R(2));
const li=R(628071145232134n,1000000000000000n), ext=R(463,10000000);
const final=div(li,add(R(1),div(mul(li,add(claimed,ext)),kHi)));
const ceiling=R(628067239,1000000000);
if(!lt(final,ceiling))throw Error('rounding');
const decimal=([a,b])=>Number((a*1000000000000000000n)/b)/1e18;
return {floors:[20,21,22].map(em), minimumEdges:arg, price:decimal(R(best,den)),
 previous:decimal(previous),improvement:decimal(improvement),cap:decimal(target),
 nextCap:decimal(runner), newOutwardComparison:decimal(final), ceiling:decimal(ceiling)};
}
const fs=require('node:fs');
const crypto=require('node:crypto');
const blobs=['c5be011c7dd913e43d87f8b4bbb74a6cec0cd1ed','34d63c378dab05959eabc70037bd49c54cb47298','458745d414b6e4e3d6dea69590ccc667df32a3eb'];
const read=(p,i)=>{const data=fs.readFileSync(p);const id=crypto.createHash('sha1').update('blob '+data.length+'\0').update(data).digest('hex');if(id!==blobs[i])throw Error('unexpected Git blob for '+p);return JSON.parse(data.toString('utf8'));};
// Arguments: d4/fresh/result.json, v32-assembly.json, data/v36-endpoint.json
console.log(strengthen(...process.argv.slice(2,5).map(read)));
