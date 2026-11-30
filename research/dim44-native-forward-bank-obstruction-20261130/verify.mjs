// Hosted-replayable proof; optional Node CLI: node verify.mjs /path/to/SpherePackings
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { join } from "node:path";
import { gunzipSync } from "node:zlib";

const S=10n**180n;
const I=(a,b=a)=>[a,b];
function floor(n,d){let q=n/d; if(n%d<0n)q--;return q}
function ceil(n,d){return -floor(-n,d)}
function parse(s){
 const [a,b="1"]=String(s).split("/");
 return [floor(BigInt(a)*S,BigInt(b)),ceil(BigInt(a)*S,BigInt(b))];
}
const zero=I(0n),one=I(S);
const add=(a,b)=>I(a[0]+b[0],a[1]+b[1]);
const neg=a=>I(-a[1],-a[0]);
const sub=(a,b)=>add(a,neg(b));
const bigu=(a,b)=>b>=0n?I(a[0]*b,a[1]*b):I(a[1]*b,a[0]*b);
const ratio=(a,b)=>I(floor(a[0],b),ceil(a[1],b));
const low=(a,b)=>a<b?a:b, high=(a,b)=>a>b?a:b;
function mul(a,b){
 if(a[0]>=0n && b[0]>=0n) return I(floor(a[0]*b[0],S),ceil(a[1]*b[1],S));
 const x=a[0]*b[0],y=a[0]*b[1],z=a[1]*b[0],w=a[1]*b[1];
 return I(floor(low(low(x,y),low(z,w)),S),ceil(high(high(x,y),high(z,w)),S));
}
function recip(a){assert(a[0]>0n);return I(floor(S*S,a[1]),ceil(S*S,a[0]));}
const div=(a,b)=>mul(a,recip(b));
function pow(a,n){let k=one;for(;n;n>>=1,a=mul(a,a))if(n&1)k=mul(k,a);return k;}
function evalPoly(p,x){return p.reduceRight((a,k)=>add(mul(a,x),k),zero);}
function shift(P,n){
 const R=Array(P.length).fill(zero);let d=0;
 for(let i=P.length-1;i>=0;--i,++d){
  for(let j=d;j>=1;--j)R[j]=add(R[j-1],bigu(R[j],n));
  R[0]=add(bigu(R[0],n),P[i]);
 }return R;
}
const TS=["1","63/50","133/100"].map(parse),NS=[237500000n,2480000000n,66500000000n];
let witnesses=0;
function angular(z){
 assert(z.n===44);
 const cp=z.co.map(parse),q=parse(z.q),C=z.B.map((m,i)=>m.map(r=>r.map(x=>mul(parse(x),cp[i]))));
 assert(q[0]>0n);
 const b=C[0], W=b.map((r,i)=>r.map((_,j)=>div(C.reduce((s,M)=>add(s,M[i][j]),zero),q)));
 const bil=(m,x)=>x.reduce((a,w,i)=>add(a,mul(w,x.reduce((s,v,j)=>add(s,mul(v,m[i][j])),zero))),zero);
 for(let size=1;size<=3;size++){
   let D=zero,M=b.map(()=>zero);
   for(let i=0;i<size;i++){
    const h=ratio(sub(parse(19),bigu(TS[i],13n)),6n), H=z.powers.map(k=>pow(h,k)), r=div(parse(NS[i]),q);
    D=add(D,bigu(mul(r,bil(W,H)),2n));
    M=M.map((x,j)=>add(x,mul(r,H[j])));
   }
   assert(sub(D,bil(b,M))[0]>parse("1/10000")[1]);++witnesses;
 }
}
function generate(row,type) {
 if(type==="old44") return {r:22, q:parse(row.Q[0]),p:row.P.map(parse),type};
 if(type==="cyclic44"){
  return {r:18,q:parse(row.q[0]),p:row.p.map((p,i)=>bigu(parse(p),2n**BigInt(i))),type};
 }
 const p=type==="compact42"?row.P.map(parse):row.p.map((p,i)=>bigu(parse(p),2n**BigInt(i)));
 return {r:17,q:parse((row.Q??row.q)[0]),p:p.map((x,i)=>sub(x,bigu(p[i+1]??zero,BigInt(i+1)))),type};
}
// e^(-x) directed with rational Taylor e^(x). Here 0 <= x <= 220.
// Remainder of e^x after the final term m is <= (x^(m+1)/(m+1)!) /(1-x/(m+2)).
// Use endpoint monotonicity for lower and upper e^(-x).
const ExpAt=new Map();
function exnegAt(k,d){
 const id=k.toString()+"/"+d.toString();
 const saved=ExpAt.get(id);if(saved)return saved;
 const x=I(floor(k*S,d),ceil(k*S,d));
 assert(x[0]>=0n&&x[1]<=parse(220)[0]);
 let term=one,sum=one;
 const end=x[1]<parse(40)[0]?94n:ceil(2n*x[1],S)+30n;
 for(let j=1n;j<=end;j++) {term=ratio(mul(term,x),j);sum=add(sum,term);}
 const tail=div(ratio(mul(term,x),end+1n),sub(one,ratio(x,end+2n)));
 const r=recip(I(sum[0],sum[1]+tail[1]));
 ExpAt.set(id,r);return r;
}
function proveScalar(G){
 const denom=8000n;
 const TsN=[100n,126n,133n],TsD=100n;
 const bank=G.p[0];
 const shifted=Array.from({length:39},(_,i)=>shift(G.p,BigInt(i)));
 let m=null,last=null;
 for(let k=denom;k*4n<denom*5n;k++){
   const loLam=I(floor(k*S,denom),ceil(k*S,denom));
   const hiLam=I(floor((k+1n)*S,denom),ceil((k+1n)*S,denom));
   let v=bank;
   for(let j=0;j<3;j++){
    const b=BigInt(G.r)*TsN[j],dm=denom*TsD, lk=b*k,uk=b*(k+1n);
    const A=lk/dm,y=I(floor((lk-A*dm)*S,dm),ceil((uk-A*dm)*S,dm));
    const px=evalPoly(shifted[Number(A)],y);
    const ep=I(exnegAt(uk,dm)[0],exnegAt(lk,dm)[1]);
    v=add(v,bigu(mul(px,ep),NS[j]));
   }
   const ray=I(loLam[0],hiLam[1]), pref=pow(ratio(bigu(ray,BigInt(G.r)),22n),22), res=div(mul(v,pref),G.q);
   if(m===null||m>res[0]) {m=res[0];last=k;}
 }
 assert(m>parse("407/4000")[1],G.type+" exposed lower "+Number(m)/Number(S)+" at "+last);
 return [G.type,Number(m)/Number(S),Number(last)/Number(denom)];
}
function run(D){
 angular(D.K3);angular(D.K2);
 const cards=NS.reduce((a,b)=>a+b,0n);
 assert(cards<(1n<<45n));
 const targetU=parse("17667499405165533284253891472504490468268994546271/"+(10n**55n).toString());
 let fac=1n;for(let i=1n;i<=22n;i++)fac*=i;
 const target=mul(mul(parse("99/100"),targetU),div(parse(fac),pow(parse("11/2"),22)));
 assert(target[1]<parse("407/4000")[0]);
 const R=[["old44",D.S44],["cyclic44",D.C44],["compact42",D.S42],["cyclic42",D.C42]].map(([t,x])=>proveScalar(generate(x,t)));
 return {angularChecks:witnesses,radii:["1","63/50","133/100"],weights:NS.map(String),threshold:Number(target[1])/Number(S),strictCommonFloor:"407/4000",bounds:R};
}
function pa(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]??zero,b[i]??zero));}
function ps(a,b){return a.map(x=>mul(x,b));}
function pm(a,b){const out=Array(a.length+b.length-1).fill(zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)out[i+j]=add(out[i+j],mul(a[i],b[j]));return out}
function pp(a,p){let b=[one];for(;p;p>>=1,a=pm(a,a))if(p&1)b=pm(b,a);return b}
function bin(n,k){let x=1n;if(k>n)return 0n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x}
function bern(p){
 const d=p.length-1,B=[];
 for(let k=0;k<=d;k++) {
  let v=zero;for(let j=0;j<=k;j++)v=add(v,ratio(bigu(p[j],bin(k,j)),bin(d,j)));B.push(v);
 }return B
}
function split(B){
 let A=B.slice(), U=[A[0]], V=[A.at(-1)];
 while(A.length>1){
   A=A.slice(0,-1).map((x,j)=>ratio(add(x,A[j+1]),2n));
   U.push(A[0]);V.push(A.at(-1));
 }return [U,V.reverse()]
}
function posBern(p){
 let count=0;
 const q=[[bern(p),0]];
 while(q.length){
   const [b,d]=q.pop();++count;
   if(b.every(t=>t[0]>0n))continue;
   assert(b[0][0]>0n&&b.at(-1)[0]>0n&&d<24,"angular dilation proof failed");
   for(const x of split(b))q.push([x,d+1]);
 }
 return count;
}
function angularDilation(z){
 const cp=z.co.map(parse),q=parse(z.q),C=z.B.map((m,i)=>m.map(r=>r.map(x=>mul(parse(x),cp[i]))));
 const b=C[0],W=b.map((r,i)=>r.map((_,j)=>div(C.reduce((s,M)=>add(s,M[i][j]),zero),q)));
 const R=parse("19/13");
 let counts=[];
 for(let size=1;size<=3;size++){
   const end=div(R,TS[size-1]), dg=sub(end,one), upto=z.powers.length;
   let D=[zero],M=Array.from({length:upto},()=>[zero]);
   // In the singleton case remove h_1^(2min power), positive until the endpoint.
   // There h_1=0 and the true original expression is (exactly) zero.
   const factor=size===1?Math.min(...z.powers):0;
   for(let i=0;i<size;i++){
    const h=[ratio(sub(parse(19),bigu(TS[i],13n)),6n), neg(ratio(mul(bigu(TS[i],13n),dg),6n))];
    const H=z.powers.map(k=>pp(h,k-factor)), r=div(parse(NS[i]),q);
    for(let j=0;j<upto;j++){
     M[j]=pa(M[j],ps(H[j],r));
     for(let k=0;k<upto;k++)D=pa(D,ps(pm(H[j],H[k]),bigu(mul(r,W[j][k]),2n)));
    }
   }
   for(let j=0;j<upto;j++)for(let k=0;k<upto;k++)D=pa(D,ps(pm(M[j],M[k]),neg(b[j][k])));
   counts.push(posBern(D));
 }
 return counts;
}

const etas={old44:"5/100000000000000",cyclic44:"1/100000000000",compact42:"11/10000000000000",cyclic42:"1/100000000000"};
function proveLargeScalar(G){
 const eta=parse(etas[G.type]),end=220n,den=20n,start=25n*BigInt(G.r);
 const all=NS.reduce((a,b)=>a+b,0n);
 let coeff=G.p.map(x=>I(high(-x[0],x[1])));
 const abs=mul(evalPoly(coeff,parse(220)),exnegAt(220n,1n));
 assert(abs[1]<eta[0],G.type+" absolute tail");
 // Each nonnegative monomial envelope x^k exp(-x) is decreasing for x>=220>degree.
 const shifts=new Map();
 let k=start,n=0,min=null,at=null;
 while(k<end*den){
   const next=low(end*den,k<40n*den?k+1n:k<100n*den?k+5n:k+20n);
   const anchor=k/den;
   if(!shifts.has(anchor))shifts.set(anchor,shift(G.p,anchor));
   const y=I(floor((k-anchor*den)*S,den),ceil((next-anchor*den)*S,den));
   const ps=evalPoly(shifts.get(anchor),y);
   if(ps[0]<0n){
    const p=mul(ps,I(exnegAt(next,den)[0],exnegAt(k,den)[1]));
    if(min===null||min>p[0]){min=p[0];at=k;}
    assert(p[0]>-eta[0],G.type+" tail sign at "+k+" lower "+Number(p[0])/Number(S));
   }
   ++n;k=next;
 }
 const warm=pow(parse((5n*BigInt(G.r)).toString()+"/88"),22);
 const expr=div(mul(warm,sub(G.p[0],bigu(eta,all))),G.q);
 assert(expr[0]>parse("407/4000")[1],G.type+" absolute prefactor");
 return [G.type,n,Number(expr[0])/Number(S),Number(min)/Number(S),Number(at)/Number(den)];
}

function runAll(data){
 const r=run(data),d=[angularDilation(data.K3),angularDilation(data.K2)];
 const L=[["old44",data.S44],["cyclic44",data.C44],["compact42",data.S42],["cyclic42",data.C42]];
 return {...r,angularDilationControlBoxes:d,largeDilations:L.map(([t,G])=>proveLargeScalar(generate(G,t)))};
}
const paths={
  "K3": [
    "verifications/lattice/compact_power6_adapted_20261117/dim44/input/frozen.json",
    "52f9fda085eae96d2d7d8bd5c5b7905693ed370a"
  ],
  "K2": [
    "verifications/lattice/compact_matrix44_45_20261117/input44/frozen.json",
    "f4d426500ae0b34ee33f56408c4e39bb907be119"
  ],
  "S44": [
    "verifications/lattice/compact_power6_adapted_20261117/dim44/input/root_repair/repaired.json.gz",
    "821a04375014082c84c6c166b5836fb7182612af"
  ],
  "C44": [
    "verifications/lattice/dim44/certificate.json.gz",
    "a0fc5dbdcdc4d92c8e1ad4a2e87aaad389effded"
  ],
  "S42": [
    "verifications/lattice/compact_power6_40_42_20261117/dim42/input/root_repair/repaired.json.gz",
    "fc09405729841f0029c9e018d76f87e810258f29"
  ],
  "C42": [
    "verifications/lattice/dim42_own/certificate.json.gz",
    "3b26f1bf6b17b6338d6bda1ca652a98bba64fdc2"
  ]
};
const root=process.argv[2]??".";
const data=Object.fromEntries(Object.entries(paths).map(([id,[p,sha]])=>{
 const f=readFileSync(join(root,p)), h=createHash("sha1").update("blob "+f.length+"\0").update(f).digest("hex");
 assert.equal(h,sha,p);
 return [id,JSON.parse(p.endsWith(".gz")?gunzipSync(f).toString("utf8"):f.toString("utf8"))];
}));
console.log(JSON.stringify(runAll(data),null,2));
