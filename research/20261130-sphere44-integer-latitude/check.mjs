import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { gunzipSync } from "node:zlib";
import { join } from "node:path";
// Exact candidate/witness evaluator. Arguments D.K3 and D.S44 are the pinned native files.
function runAll(D) {
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){const s=a%b;a=b;b=s;}return a;};
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);assert(d!==0n);const g=(d<0n?-1n:1n)*gcd(n,d);return[n/g,d/g];};
const C=(x)=>{
  const v=String(x);
  if(v.includes("/")){const [a,b]=v.split("/");return Q(a,b);}
  if(v.includes(".")){ const neg=v.startsWith("-"),[a,b]=v.replace(/^-/,"").split(".");return Q((neg?"-":"")+(a||"0")+b,10n**BigInt(b.length));}
  return Q(v);
};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a), pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const signed=x=>x[0]===0n?0:x[0]>0n?1:-1;
const gt=(a,b)=>signed(sub(a,b))>0, lt=(a,b)=>gt(b,a), eq=(a,b)=>!gt(a,b)&&!lt(a,b);
const Z=Q(0), ONE=Q(1);
const sum=(...a)=>a.reduce(add,Z), dot=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),Z);
const scale=(a,s)=>a.map(x=>mul(x,s)), ax=(a,b)=>a.map((x,i)=>add(x,b[i])), dx=(a,b)=>a.map((x,i)=>sub(x,b[i]));
const form=(a,M)=>dot(a,M.map(b=>dot(a,b))), num=x=>Number(x[0]*10n**25n/x[1])/1e25;
const d=D.K3;
assert(d.n===44&&String(d.powers)==="6,9,12"&&d.co.length===10);
const W=d.B.map((B,j)=>B.map(row=>row.map(x=>mul(C(x),C(d.co[j]))))), z=d.z.map(C), q=C(d.q);
assert(eq(q,sum(...d.co.map(C))));
function solve(M,y) {
 const A=M.map((r,i)=>[...r,y[i]]);
 for(let i=0;i<3;i++){
  assert(gt(A[i][i],Z));
  const p=A[i][i];A[i]=A[i].map(x=>div(x,p));
  for(let j=0;j<3;j++)if(j!==i){const v=A[j][i];A[j]=dx(A[j],scale(A[i],v));}
 }
 return A.map(r=>r[3]);
}
const star=solve(W[0],z.map(neg)), s=form(star,W[0]);
assert(eq(sub(C(d.s),s),C("1/1000000000000")));
const fac=Array.from({length:22},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
const bin=Array.from({length:22},(_,i)=>BigInt(i+23)).reduce((a,b)=>a*b,1n)/fac;
const U=C("17667499405165533284253891472504490468268994546271/"+10n**55n);
const T=mul(U,C(".99")), V=div(pow(C("11/2"),22),C(fac)), normGoal=div(T,V);
assert(eq(C(D.S44.Q[0]),ONE));
const need=sub(add(C(D.S44.P[0]),s),normGoal);
assert(gt(need,C(".00107"))); // even with all nonnegative original residual expense waived

// Section and Hermite verification envelope, in physical squared dual norm b.
const U43=C("25359881069348761410666975141/10000000000000000000000000000000000"); // pinned exact replay
const vr=mul(C("157/50"),Q(bin,4n**22n)); // V44/V43 > vr
const lo=div(mul(C(2),T),mul(vr,U43));
assert(lt(sq(lo),C(39)));
const vrUpper=mul(C("22/7"),Q(bin,4n**22n));
assert(gt(sq(div(mul(C(2),T),mul(vrUpper,U43))),C(13)));
assert(gt(mul(C(fac),U),pow(div(mul(C(39),sq(C("22/7"))),C(16)),11)));

// Construct radial moment measure exactly equal to the Schur center.
const D0=sub(star[0],star[1]), D1=sub(star[1],star[2]);
const H=[ONE,C(".99"),C(".3")], Y=H.map(t=>pow(t,3));
const k=div(sub(D1,mul(Y[2],D0)),sub(Y[1],Y[2]));
const w1=div(k,sub(ONE,Y[1])), w2=div(sub(D0,k),sub(ONE,Y[2])), w0=sub(star[0],add(w1,w2));
const mass=[w0,w1,w2].map((w,i)=>div(w,pow(H[i],6)));
assert(mass.every(x=>gt(x,Z)));
const rawH=H.map(h=>d.powers.map(p=>pow(h,p)));
const ahead=rawH.reduce((x,a,i)=>ax(x,scale(a,mass[i])),[Z,Z,Z]);
assert(ahead.every((x,i)=>eq(x,star[i])));
const R=H.map(h=>div(sub(C(19),mul(C(6),h)),C(13)));
assert(R.every(x=>!lt(x,ONE)&&lt(x,C("19/13"))));

// Latitude at b=39 and a given primal radius t uses X=b*t and k^2=0,1,4,... .
const b=C(39), ds=[4,4,4], dims=C(44);
function projectMom(X,j) {
 let a=ONE;
 for(let i=0;i<j;i++)a=mul(a,div(mul(X,C(2*i+1)),C(44+2*i)));
 return a;
}
function probs(X,m) {
 const nodes=Array.from({length:m+1},(_,i)=>C(i*i));
 return nodes.map((x,i)=>{
  let p=[ONE], den=ONE;
  for(let j=0;j<=m;j++)if(j!==i){
   const v=nodes[j];
   const f=Array(p.length+1).fill(Z);
   for(let k=0;k<p.length;k++){ f[k+1]=add(f[k+1],p[k]); f[k]=sub(f[k],mul(v,p[k])); }
   p=f;den=mul(den,sub(x,v));
  }
  return div(sum(...p.map((c,k)=>mul(c,projectMom(X,k)))),den);
 });
}
const X=R.map(t=>mul(b,t)), P=X.map((x,i)=>probs(x,ds[i]));
for(let i=0;i<X.length;i++){
 assert(P[i].every(x=>gt(x,Z))&&eq(sum(...P[i]),ONE));
 assert(gt(X[i],C(ds[i]**2)));
 for(let k=1;k<=ds[i];k++){
   assert(eq(sum(...P[i].map((w,j)=>mul(w,pow(C(j*j),k)))),projectMom(X[i],k)));
 }
}
const N=P.map((p,i)=>p.map(v=>{
 const A=mul(mul(q,mass[i]),v);
 return 2n*(A[0]/(2n*A[1])); // discard a fractional antipodal pair
}));
assert(N.every(r=>r.every(n=>n>0n&&n%2n===0n)));
assert(N[0].reduce((s,x)=>s+x,0n)<220788272n&&N[0][0]<153813582n);
assert(N.flat().reduce((s,x)=>s+x,0n)<(1n<<45n)-2n);
function projectiveCap(n,a,j) {
 // For signed vectors, twice the projective Delsarte bound from x^(2j)(x^2-c^2).
 const cc=sq(sub(ONE,div(ONE,mul(C(2),a))));
 let mu=ONE;for(let i=0;i<j;i++)mu=mul(mu,C((2*i+1)+"/"+(n+2*i)));
 const de=mul(mu,sub(C((2*j+1)+"/"+(n+2*j)),cc));assert(gt(de,Z));
 return div(mul(C(2),sub(ONE,cc)),de);
}
const extraCaps=R.map((a,j)=>projectiveCap(44,a,j<2?7:15));
const layer0Caps=R.map((a,j)=>projectiveCap(43,a,j<2?7:15));
for(let j=0;j<R.length;j++){
 assert(lt(C(N.slice(0,j+1).flat().reduce((s,x)=>s+x,0n)),extraCaps[j]));
 assert(lt(C(N.slice(0,j+1).reduce((s,row)=>s+row[0],0n)),layer0Caps[j]));
}
function zonals(z) { // z = cos^2; write G_j(cos) as cos^(j mod 2) times g_j(z)
 const V=[ONE,ONE];
 for(let j=1;j<18;j++){
  const factor=j%2?z:ONE;
  V.push(div(sub(mul(mul(C(2*j+42),factor),V[j]),mul(C(j),V[j-1])),C(j+42)));
 }
 return V.filter((_,i)=>i%2===0);
}
const obs=Array.from({length:10},()=>[Z,Z,Z]);
for(let i=0;i<X.length;i++)for(let k=0;k<N[i].length;k++){
 const moments=zonals(div(C(k*k),X[i])), n=div(C(N[i][k]),q);
 for(let j=0;j<10;j++)obs[j]=ax(obs[j],scale(rawH[i],mul(n,moments[j])));
}
const energy=obs.map((v,j)=>form(j===0?dx(v,star):v,W[j]));
assert(energy.every(e=>!lt(e,Z)));
const cost=sum(...energy);
assert(lt(cost,C(".0000000009")));
assert(gt(need,mul(C(1000000),cost)));

// Same mechanism gives a nonzero exact conditional release on 13 <= b <= 14.
const g=[Z,C("2/13"),C("11/13")], e=[Z,Z,ONE], mu=C("3/2024");
function lowBand(b){
 const L=[
   dx(scale(g,mu),scale(e,div(ONE,mul(C(44),b)))),
   scale(dx(scale(g,C("1/8")),scale(e,div(ONE,b))),C("43/44")),
   scale(g,C("1935/2208"))
 ];
 return [dot(L[0],star),sum(...L.map((v,j)=>dot(v,solve(W[j],v))))];
}
const low=lowBand(C(13)), high=lowBand(C(14));
assert(gt(star[2],Z)); // constant of layer inequality monotone as b increases
assert(lt(high[0],C("-.000086")));
assert(lt(low[1],C(".000452"))&&lt(high[1],C(".000452"))); // convex in 1/b
assert(gt(div(sq(C(".000086")),C(".000452")),C("1/62500")));
return {b:39, nativeSchur:num(s), normGoal:num(normGoal), minimumNecessaryNumeratorRelease:num(need),
  radii:R.map(x=>x[0]+"/"+x[1]), actualReferenceSchurPoint:star.map(num),
  signedIntegerPopulations:N.map(r=>r.map(String)), formalAngularCosts:energy.map(num),
  formalTotalCost:num(cost), simpleWholeShellCaps:extraCaps.map(num), simpleZeroLayerCaps:layer0Caps.map(num), lowB:[13,14], lowBUniformRelease:"1/62500", exact:"pass"};
}
const paths={
  "K3": [
    "verifications/lattice/compact_power6_adapted_20261117/dim44/input/frozen.json",
    "52f9fda085eae96d2d7d8bd5c5b7905693ed370a"
  ],
  "S44": [
    "verifications/lattice/compact_power6_adapted_20261117/dim44/input/root_repair/repaired.json.gz",
    "821a04375014082c84c6c166b5836fb7182612af"
  ]
};
const root=process.argv[2]??".";
const data={};
for(const [k,[p,sha]] of Object.entries(paths)){
 const bytes=readFileSync(join(root,p));
 assert.equal(createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex"),sha);
 data[k]=JSON.parse(p.endsWith(".gz")?gunzipSync(bytes).toString("utf8"):bytes.toString("utf8"));
}
console.log(JSON.stringify(runAll(data),null,2));
