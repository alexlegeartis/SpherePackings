// Replay: node verify.mjs /path/to/alexlegeartis/SpherePackings
// All proofs below use directed fixed-point BigInt; diagnostic decimals follow exact assertions.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { join } from "node:path";
import { gunzipSync } from "node:zlib";

const S=10n**500n;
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
 const R=parse("19/13"), start=parse("12999997/13000000");
 let counts=[];
 for(let size=1;size<=3;size++){
   const end=div(R,TS[size-1]), dg=sub(end,start), upto=z.powers.length;
   let D=[zero],M=Array.from({length:upto},()=>[zero]);
   // In the singleton case remove h_1^(2min power), positive until the endpoint.
   // There h_1=0 and the true original expression is (exactly) zero.
   const factor=size===1?Math.min(...z.powers):0;
   for(let i=0;i<size;i++){
    const h=[ratio(sub(parse(19),mul(bigu(TS[i],13n),start)),6n), neg(ratio(mul(bigu(TS[i],13n),dg),6n))];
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


const TAIL=[19000000n,12999997n], T3=[[1n,1n],[63n,50n],[133n,100n]];
const N1=239000000n, ALL=1n<<45n;
const oldmass=NS.reduce((a,b)=>a+b,0n);
const num=x=>Number(x/10n**350n)/1e150;
function shRatio(z) {
 const m=z.powers.length;
 const C=z.B.map((M,k)=>M.map(r=>r.map(x=>mul(parse(x),parse(z.co[k])))));
 const p=Array(m*2-1).fill(zero);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  const a=C.reduce((r,M)=>add(r,M[i][j]),zero);
  p[i+j]=add(p[i+j],sub(bigu(a,2n),bigu(C[0][i][j],N1)));
 }
 const max=pow(parse("2000001/2000000"),z.powers[1]-z.powers[0]);
 return posBern(p.map((x,i)=>mul(x,pow(max,i))));
}
function rawSource(k,d){
 if(k==="S46"||k==="C46"){
  assert(d.n===46&&d.tau==="48");
  return [d.p.map((p,j)=>bigu(parse(p),2n**BigInt(j))),d.q.map((p,j)=>bigu(parse(p),2n**BigInt(j)))];
 }
 if(k==="Z46"){
  assert(d.dimension===46&&d.Q[0]==="1"&&d.fourier_nonnegative_by_positive_factors===true);
  return [d.P.map(parse),d.Q.map(parse)];
 }
 assert(k==="G46"&&d.dimension===46);
 return [d.physical_polynomial.map(parse),d.fourier_polynomial.map(parse)];
}
function inverse(p) {
 p=p.slice();
 for(let i=p.length-2;i>=0;i--)p[i]=add(p[i],bigu(p[i+1],BigInt(i+1)));
 return p;
}
function proveSingle(k,d){
 const [p0,q]=rawSource(k,d), p=inverse(p0), cp=new Map();
 const a0=p[0], q0=q[0], target=parse("51/500"), t0=parse(26), den=8192n;
 const base=div(mul(pow(ratio(t0,22n),22),p[0]),q0);
 assert(q0[0]>0n&&base[0]>target[1]&&p[0][0]>0n); // all A>=26 by nonnegative origin/annular costs
 const poly=(l,h,n,d)=>{
  const ld=den*d, ll=l*n,hh=h*n, i=ll/ld;
  if(!cp.has(i))cp.set(i,shift(p,i));
  const v=I(floor((ll-i*ld)*S,ld),ceil((hh-i*ld)*S,ld));
  return mul(evalPoly(cp.get(i),v),I(exnegAt(hh,ld)[0],exnegAt(ll,ld)[1]));
 };
 const X=Array.from({length:16},(_,i)=>[(10n+BigInt(i))*den,(11n+BigInt(i))*den]);
 const used=[0,0,0,0];let count=0,worst;
 while(X.length){
  const [l,h]=X.pop();++count;
  const raya=I(floor(l*S,den),ceil(h*S,den)), pref=div(pow(ratio(raya,22n),22),q0);
  const b=poly(l,h,...T3[0]), c=poly(l,h,...T3[1]), d2=poly(l,h,...T3[2]), e=poly(l,h,...TAIL);
  const gain=(m)=>bigu(I(high(0n,e[0]),high(0n,e[1])),m);
  const w=[
   a0,
   add(a0,gain(ALL)),
   add(add(a0,bigu(b,N1)),gain(ALL-N1)),
   add(add(a0,add(add(bigu(b,NS[0]),bigu(c,NS[1])),bigu(d2,NS[2]))),gain(ALL-oldmass))
  ].map(z=>mul(pref,z));
  let j=0;for(let i=1;i<w.length;i++)if(w[i][0]>w[j][0])j=i;
  if(w[j][0]>target[1]){++used[j];worst=worst===undefined?w[j][0]:low(worst,w[j][0]);continue;}
  assert(h-l>1n,k+" unresolved A "+Number(l)/Number(den)+" enclosure "+num(w[j][0]));
  const m=(l+h)/2n;X.push([l,m],[m,h]);
 }
 return [k,count,used,num(worst),num(base[0])];
}
function nominal(D){
 const [p,q]=rawSource("S46",D);const F=inverse(p);
 const A=parse("45/2"),pref=div(pow(ratio(A,22n),22),q[0]);
 const one=div(mul(evalPoly(F,A),exnegAt(45n,2n)),q[0]);
 const f1=mul(pow(ratio(A,22n),22),one);
 const old=TS.map((t,i)=>{
   const raw=T3[i], x=mul(A,t);
   return bigu(mul(mul(pref,evalPoly(F,x)),exnegAt(45n*raw[0],2n*raw[1])),NS[i]);
 });
 const f0=mul(pref,F[0]), ow=old.reduce(add,f0), sw=add(f0,bigu(f1,N1));
 assert(ow[0]>parse("96911/1000000")[1]&&ow[1]<parse("96913/1000000")[0]);
 assert(sw[0]>parse("10478/100000")[1]&&sw[1]<parse("10479/100000")[0]);
 return [num(ow[0]),num(sw[0])];
}
function lineOnly(D,U,fac){
 const [_,q]=rawSource("S46",D);
 const x=17n;
 let lo=zero, hi=zero;
 for(let m=1n;m<=4n;m++){
  const t=m*m*x,w=div(mul(evalPoly(q,parse(t)),pow(exnegAt(t,2n),2)),q[0]);
  lo=add(lo,bigu(w,2n));hi=lo;
 }
 // For m>=5 each |Q_j| (17m²)^j e^(-17m²) drops by a ratio <1/2.
 // Ratio <= exp(2j/m - 17(2m+1)) <= exp(242/5 -187) < 1/2.
 assert(q.length<=122);
 const absq=q.map(b=>I(high(-b[0],b[1]))), t=25n*x;
 const first=div(mul(evalPoly(absq,parse(t)),pow(exnegAt(t,2n),2)),q[0]);
 hi=add(hi,bigu(first,4n));
 assert(lo[0]>0n&&hi[1]<parse("1/100000000")[0], "line tail "+[num(lo[0]),num(hi[1]),num(first[1])]);
 // Old Hermite bound contains x=17 in the whole near-miss range A<=22.9.
 // Its cap is 16(22! U)^(1/11)/A, with pi canceling.
 assert(mul(parse(fac),U)[0]>pow(parse("3893/160"),11)[1],"Hermite cap");
 return [num(lo[0]),num(hi[1]),num(first[1])]; 
}
function runAll(D){
 const U=parse("17667499405165533284253891472504490468268994546271/"+(10n**55n).toString());
 let fac=1n;for(let i=1n;i<=22n;i++)fac*=i;
 const target=mul(mul(parse("99/100"),U),div(parse(fac),pow(parse("11/2"),22)));
 assert(target[1]<parse("51/500")[0]);
 const old=[angularDilation(D.K3),angularDilation(D.K2)]; const genuine=[exactA2(D.K3),exactA2(D.K2)];
 const is=[shRatio(D.K3),shRatio(D.K2)];
 const sc=nominal(D.S46);
 const recip=lineOnly(D.S46,U,fac); const short=shortLine(D.S46);
 const src=["S46","C46","Z46","G46"].map(k=>proveSingle(k,D[k]));
 return {target:num(target[1]),oldChecks:old,actualA2:genuine,extendedSingletonChecks:is,singleSourceFloor:"51/500",sampleS46At22_5:sc,reciprocalLineX17:recip,reciprocalShortLine:short,src};
}

function shortLine(D){
 const [_,q]=rawSource("S46",D);
 const q0=q[0], den=4096n, starts=[0n,1n,2n,3n,4n,5n];
 const pc=new Map(starts.map(x=>[x,shift(q,x)]));let nodes=0,lowA,lowB;
 const X=starts.map(x=>[x*den,(x+1n)*den]);
 while(X.length){
  const [l,h]=X.pop();++nodes;const t=l/den;
  const y=I(floor((l-t*den)*S,den),ceil((h-t*den)*S,den));
  const v=div(bigu(mul(evalPoly(pc.get(t),y),I(exnegAt(h,den)[0],exnegAt(l,den)[1])),2n),q0);
  const need=h<=4n*den?parse("7/100"):parse("1/99");
  if(v[0]>need[1]){
   lowB=lowB===undefined?v[0]:low(lowB,v[0]);
   if(h<=4n*den)lowA=lowA===undefined?v[0]:low(lowA,v[0]);
   continue;
  }
  assert(h-l>1n,"short line x "+Number(l)/Number(den)+" mass "+num(v[0]));
  const m=(l+h)/2n; X.push([l,m],[m,h]);
 }
 return [nodes,num(lowA),num(lowB)];
}

function exactA2(z){
 const n=z.n,m=z.powers.length,x=parse("1/2"), C=[one,x];
 for(let j=1;j<2*(z.co.length-1);j++)
   C.push(ratio(sub(bigu(mul(x,C[j]),BigInt(2*j+n-2)),bigu(C[j-1],BigInt(j))),BigInt(j+n-2)));
 const p=Array(2*m-1).fill(zero), qq=Array(2*m-1).fill(zero);
 const A=z.B.map((B,k)=>B.map(r=>r.map(s=>mul(parse(s),parse(z.co[k])))));
 for(let j=0;j<m;j++)for(let k=0;k<m;k++){
  p[j+k]=add(p[j+k],A.reduce((r,M,i)=>add(r,mul(M[j][k],C[2*i])),zero));
  const R=sub(bigu(A.reduce((r,M)=>add(r,M[j][k]),zero),2n),bigu(A[0][j][k],200000000n));
  qq[j+k]=add(qq[j+k],div(bigu(R,200000000n),parse(z.q)));
 }
 const T=shift(p,1n), H=pow(parse("2000001/2000000"),z.powers[1]-z.powers[0]);
 assert(T[0][1]<0n&&T.slice(1).every(v=>v[0]>0n));
 const bad=evalPoly(p,H);
 assert(bad[0]>parse("1/1000000")[1]);
 const mass=qq.map((x,i)=>add(x,bigu(p[i],489000n)));
 const N=posBern(mass.map((x,i)=>bigu(x,2n**BigInt(i))));
 assert(shift(mass,2n).every(x=>x[0]>0n));
 return [num(T[0][0]),num(bad[0]),N];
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
  "S46": [
    "verifications/lattice/dim46/certificate.json.gz",
    "1c886a67c4eba8ea68cb3028c2d9e7abe3d2e977"
  ],
  "C46": [
    "verifications/lattice/dim46_cyclic/certificate.json.gz",
    "316082aa1b6e3b9ea337ef3b562a6cd2be431664"
  ],
  "Z46": [
    "verifications/lattice/compact_matrix46_new_20261117/proof/input/root_repair46/repaired.json",
    "d7349c093615baa44078ff5f5ab332a70b708ff2"
  ],
  "G46": [
    "verifications/dim46/certificate.json",
    "0dd155b2018622c22376d750d4993a7a0b247e2a"
  ]
};
const root=process.argv[2]??".";
const data=Object.fromEntries(Object.entries(paths).map(([id,[p,sha]])=>{
 const f=readFileSync(join(root,p));
 const h=createHash("sha1").update("blob "+f.length+"\0").update(f).digest("hex");
 assert.equal(h,sha,p);
 return [id,JSON.parse(p.endsWith(".gz")?gunzipSync(f).toString("utf8"):f.toString("utf8"))];
}));
console.log(JSON.stringify(runAll(data),null,2));
