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


/* Shared physical rank-two Gram, and one density in the target-violating envelope. */
const Bg=C(39), off=C(8), detG=C(1457), kap=div(detG,Bg), piLo=C("333/106"),piHi=C("355/113");
const U42=C("173301867749294093/50000000000000000000000");
const testDensity=mul(U,C("199/200")), v44hi=div(pow(div(piHi,C(4)),22),C(fac));
assert(gt(testDensity,T));
const relLo=div(mul(piLo,Q(bin,4n**22n)),C(2));
// |y|² ≤ Hermite44 and inclusion in the canonical bound.
assert(lt(pow(Bg,44),sq(div(mul(U,testDensity),sq(v44hi)))));
// Shortest nonparallel projected reciprocal vector may have squared length κ.
assert(lt(mul(Bg,pow(kap,43)),sq(div(mul(mul(U43,relLo),testDensity),sq(v44hi)))));
// Orthogonal 39×39 fails the quotient upper bound, even with incumbent density U.
const v44lo=div(pow(div(piLo,C(4)),22),C(fac));
const relHi=div(mul(piHi,Q(bin,4n**22n)),C(2));
assert(gt(pow(Bg,44),sq(div(mul(mul(U43,relHi),U),sq(v44lo)))));
// Primal 43-section and 42-section necessary comparisons.
assert(lt(sq(div(testDensity,mul(U43,relLo))),Bg));
assert(lt(sq(div(mul(C(88),testDensity),mul(U42,piLo))),detG));
// Gauss reduction and no shorter vector in the explicit 2D reciprocal plane.
assert(lt(mul(C(2),off),Bg)&&eq(sub(sq(Bg),sq(off)),detG)&&gt(kap,C(37)));
assert(gt(mul(C(4),kap),Bg));

const polyPlus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,k)=>add(a[k]??Z,b[k]??Z));
const polyTimes=(a,b)=>{
 const z=Array(a.length+b.length-1).fill(Z);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=add(z[i+j],mul(a[i],b[j]));
 return z;
};
const momentCache=new Map();
function moment1(n,j) {
 if(j%2)return Z;
 const key=n+','+j;if(momentCache.has(key))return momentCache.get(key);
 let s=ONE;
 for(let i=0;i<j/2;i++)s=mul(s,Q(2*i+1,n+2*i));
 momentCache.set(key,s);return s;
}
const gpolys=(n,max)=>{
 const G=[[ONE],[Z,ONE]];
 for(let j=1;j<max;j++)G.push(scale(polyPlus(scale([Z,...G[j]],C(2*j+n-2)),scale(G[j-1],C(-j))),Q(1,j+n-2)));
 return G;
};

const nodes=Array.from({length:9},(_,j)=>j-4);
const lag=nodes.map(n=>nodes.filter(k=>k!==n).reduce((p,k)=>polyTimes(p,[Q(-k,n-k),Q(1,n-k)]),[ONE]));
const wc=new Map();
function wick(a,b){
 if(a<0||b<0||(a+b)%2)return 0n;
 if(a+b===0)return 1n;
 const k=a+','+b;
 if(!wc.has(k))wc.set(k,a?BigInt((a-1)*39)*wick(a-2,b)+BigInt(b*8)*wick(a-1,b-1):BigInt((b-1)*39)*wick(a,b-2));
 return wc.get(k);
}
function moment2(a,b,t){
 if((a+b)%2)return Z;
 let u=C(wick(a,b));
 for(let i=0;i<(a+b)/2;i++)u=mul(u,div(t,C(44+2*i)));
 return u;
}
const projected2=(k,l)=>Q(39*(k*k+l*l)-16*k*l,1457);
const omit=(k,l)=>Math.abs(k*l)===12&&k*l<0;
const shells=R.map((t,i)=>{
 const M=nodes.map((_,a)=>nodes.map((_,b)=>moment2(a,b,t)));
 const weights=lag.map(p=>lag.map(r=>dot(p,M.map(row=>dot(row,r)))));
 assert(eq(sum(...weights.flat()),ONE));
 let negMass=Z,illegalMass=Z,discarded=Z;
 const pts=[];
 for(let a=0;a<nodes.length;a++)for(let b=0;b<nodes.length;b++){
  const k=nodes[a],l=nodes[b],w=weights[a][b],p2=projected2(k,l);
  assert(eq(w,weights[b][a])&&eq(w,weights[8-a][8-b]));
  if(lt(w,Z)){negMass=sub(negMass,w);continue;}
  if(!lt(p2,t)){illegalMass=add(illegalMass,w);continue;}
  if(omit(k,l)){discarded=add(discarded,w);continue;}
  const A=mul(mul(q,mass[i]),w);
  const N=2n*(A[0]/(2n*A[1]));
  if(N)pts.push({k,l,p2,N,n:div(C(N),q)});
 }
 assert(lt(add(negMass,illegalMass),C("1/5000000")));
 return {pts,negMass,illegalMass,discarded};
});
const pop=shells.map(o=>o.pts.reduce((s,v)=>s+v.N,0n));
assert(pop[0]<220788272n&&pop.reduce((s,x)=>s+x,0n)<(1n<<45n)-2n);
for(const lab of ['k','l'])assert(shells[0].pts.filter(p=>p[lab]===0).reduce((s,x)=>s+x.N,0n)<153813582n);
for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)assert(shells.flatMap(x=>x.pts).filter(({k,l})=>(k&1)===a&&(l&1)===b).reduce((s,x)=>s+x.N,0n)<(1n<<43n));
// This witnesses genuine correlations, not two separately chosen signed measures.
const kk=shells.map((o,i)=>div(o.pts.reduce((a,v)=>add(a,mul(v.n,C(v.k*v.l))),Z),mass[i]));
for(let i=0;i<3;i++)assert(lt(sq(sub(kk[i],mul(R[i],Q(8,44)))),C(".00000001")));

/* Exact Delsarte necessary upper bounds for cumulative affine fibers.
   Candidate kernels use finite Hankel linear systems; their sign tests, and the
   successful comparison, are re-certified rationally for every used fiber. */
function linear(M,b,op) {
 const {add,sub,mul,div,signed}=op,A=M.map((r,i)=>[...r,b[i]]);
 for(let i=0;i<b.length;i++){
  assert(signed(A[i][i])>0);
  const p=A[i][i];A[i]=A[i].map(x=>div(x,p));
  for(let j=0;j<b.length;j++)if(j!==i){const k=A[j][i];A[j]=A[j].map((v,s)=>sub(v,mul(k,A[i][s])));}
 }
 return A.map(r=>r.at(-1));
}
const OPS={add,sub,mul,div,signed};
const db=new Map();let maxFiberDegree=0, fiberChecks=0;
const recipes={"44,1,1":[[7,false]],"44,653,650":[[7,false]],"44,86,65":[[11,false]],"42,805,1457":[[2,false]],"42,858,1457":[[2,false]],"42,833,1457":[[2,false]],"42,730,1457":[[1,true]],"42,29,47":[[3,false]],"42,1046,1457":[[4,false]],"42,1115,1457":[[4,true]],"42,1106,1457":[[4,false]],"42,1019,1457":[[4,false]],"42,854,1457":[[2,false]],"42,39,47":[[5,false]],"42,1294,1457":[[6,false]],"42,1301,1457":[[6,false]],"42,1230,1457":[[5,false]],"42,23,31":[[4,false]],"42,45,47":[[6,true]],"42,1418,1457":[[7,false]],"42,29,31":[[6,true]],"42,1,1":[[7,false]],"42,527621,947050":[[2,false]],"42,562071,947050":[[2,true]],"42,545821,947050":[[2,false]],"42,478871,947050":[[1,true]],"42,18991,30550":[[3,false]],"42,684271,947050":[[4,false]],"42,729121,947050":[[4,true]],"42,723271,947050":[[4,true]],"42,666721,947050":[[4,false]],"42,559471,947050":[[2,false]],"42,25491,30550":[[5,false]],"42,845471,947050":[[6,false]],"42,850021,947050":[[6,false]],"42,803871,947050":[[5,true]],"42,15043,20150":[[4,false]],"42,29391,30550":[[7,false]],"42,926071,947050":[[7,false]],"42,18943,20150":[[6,true]],"42,653,650":[[7,false]],"42,74407,94705":[[5,false]],"42,82922,94705":[[6,false]],"42,86367,94705":[[6,false]],"42,84742,94705":[[6,false]],"42,78047,94705":[[5,false]],"42,2872,3055":[[6,true]],"42,98587,94705":[[7,true]],"42,103072,94705":[[8,false]],"42,102487,94705":[[8,false]],"42,96832,94705":[[7,false]],"42,86107,94705":[[6,false]],"42,3522,3055":[[9,false]],"42,114707,94705":[[9,true]],"42,115162,94705":[[9,true]],"42,110547,94705":[[9,false]],"42,2146,2015":[[8,false]],"42,3912,3055":[[10,false]],"42,122767,94705":[[10,false]],"42,2536,2015":[[10,false]],"42,86,65":[[10,true]],"42,1962,3055":[[3,false]],"42,66282,94705":[[4,false]],"42,1496,2015":[[4,false]],"43,23,39":[[2,false]],"43,10,13":[[4,true]],"43,35,39":[[6,false]],"43,38,39":[[7,false]],"43,1,1":[[7,false]],"43,1159,1950":[[2,true]],"43,503,650":[[4,true]],"43,1759,1950":[[6,false]],"43,1909,1950":[[7,false]],"43,653,650":[[7,false]],"43,178,195":[[6,false]],"43,71,65":[[8,false]],"43,238,195":[[9,true]],"43,253,195":[[10,true]],"43,86,65":[[11,false]],"43,29,47":[[3,false]],"43,69,94":[[4,false]],"43,39,47":[[5,false]],"43,85,94":[[6,false]],"43,45,47":[[7,false]],"43,93,94":[[7,false]],"43,18991,30550":[[3,false]],"43,11283,15275":[[4,false]],"43,25491,30550":[[5,false]],"43,13883,15275":[[6,false]],"43,29391,30550":[[7,false]],"43,15183,15275":[[7,false]],"43,4899,6110":[[5,false]],"43,2872,3055":[[6,true]],"43,6459,6110":[[8,false]],"43,3522,3055":[[9,false]],"43,7499,6110":[[10,false]],"43,3912,3055":[[10,false]],"43,8019,6110":[[10,true]],"43,1962,3055":[[3,false]],"43,61,62":[[7,false]],"43,29,31":[[6,true]],"43,53,62":[[5,true]],"43,23,31":[[4,false]],"43,37,62":[[2,true]],"43,9959,10075":[[7,false]],"43,18943,20150":[[6,true]],"43,8659,10075":[[5,true]],"43,15043,20150":[[4,false]],"43,6059,10075":[[2,true]],"43,5267,4030":[[10,true]],"43,2536,2015":[[10,false]],"43,4747,4030":[[9,false]],"43,2146,2015":[[8,false]],"43,3707,4030":[[6,false]],"43,1496,2015":[[4,false]]};
function exactCap(n,c,k,even) {
 const a=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>sub(moment1(n,i+j),moment1(n,i+j+(even?2:1)))));
 const p=linear(a,Array.from({length:k},(_,i)=>pow(c,i)),OPS);
 const f=polyTimes(even?[neg(c),sub(ONE,c),ONE]:[neg(c),ONE],polyTimes(p,p));
 const G=gpolys(n,f.length-1);let r=f;
 for(let i=f.length-1;i>0;i--){
  const x=div(r[i]??Z,G[i][i]);
  if(lt(x,Z))return null;
  r=polyPlus(r,scale(G[i],neg(x)));
 }
 if(!gt(r[0],Z))return null;
 return div(sum(...f),r[0]);
}
function checkCap(n,r2,N) {
 if(N<=1n)return;
 assert(gt(r2,Z));
 const c=sub(ONE,div(ONE,mul(C(2),r2))), Nc=C(N);
 let pass=false;
 if(lt(c,Z))pass=!gt(Nc,sub(ONE,div(ONE,c)));
 else if(!signed(c))pass=N<=BigInt(2*n);
 else{
  const recipe=recipes[[n,r2[0],r2[1]].join(',')];assert(recipe,"missing rational capacity recipe");
  for(const [k,e] of recipe){
   const key=[n,...c,k,e].join(',');
   if(!db.has(key))db.set(key,exactCap(n,c,k,e));
   const bound=db.get(key);
   if(bound&&!gt(Nc,bound)){pass=true;maxFiberDegree=Math.max(maxFiberDegree,2*k-1+Number(e));break;}
  }
 }
 assert(pass,'failed fiber: '+[n,num(r2),N].join(','));
 fiberChecks++;
}
function checkFibers(n,label,rho2){
 const prefix=new Map();
 for(let i=0;i<3;i++){
  for(const v of shells[i].pts){const k=label(v);prefix.set(k,(prefix.get(k)||0n)+v.N);}
  for(const [k,N] of prefix) checkCap(n,sub(R[i],rho2(k)),N);
 }
}
checkFibers(44,()=>0,()=>Z);
checkFibers(42,({k,l})=>k+','+l,(label)=>projected2(...label.split(',').map(Number)));
for(const [a,b] of [[1,0],[0,1],[1,1],[1,-1]]){
 const norm=39*(a*a+b*b)+16*a*b;
 checkFibers(43,({k,l})=>a*k+b*l,(m)=>Q(m*m,norm));
}

/* All simultaneous plane-invariant harmonic coordinates.
   Directed BigInt interval calculus with fixed denominator 2^640. */
const F=1n<<640n;
function floor(a,b){assert(b>0n);return a>=0n?a/b:-((-a+b-1n)/b);}
const iQ=x=>[floor(x[0]*F,x[1]),-floor(-x[0]*F,x[1])], iz=iQ(Z);
const ip=(a,b)=>[a[0]+b[0],a[1]+b[1]], iminus=(a,b)=>[a[0]-b[1],a[1]-b[0]];
function im(a,b){
 let r=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
 let l=r.reduce((t,x)=>x<t?x:t),u=r.reduce((t,x)=>x>t?x:t);
 return [floor(l,F),-floor(-u,F)];
}
const sumI=(r)=>r.reduce(ip,iz);
const binom=(n,k)=>{let a=1n;for(let j=0;j<k;j++)a=a*BigInt(n-j)/BigInt(j+1);return a;};
const rr=rawH.map(v=>v.map(iQ)), weightsW=W.map(A=>A.map(v=>v.map(iQ)));
const sy=shells.map((o,i)=>o.pts.map(p=>({
  ...p, t:R[i], NQ:iQ(p.n),
  no:Array.from({length:10},(_,j)=>iQ(pow(sub(ONE,div(p.p2,R[i])),j))),
  A:Array.from({length:19},(_,j)=>BigInt(p.k)**BigInt(j)),
  B:Array.from({length:19},(_,j)=>BigInt(39*p.l-8*p.k)**BigInt(j))
})));
const hCache=new Map();
function harmonicMoment(a,b,j){
 const key=[a,b,j].join(',');if(hCache.has(key))return hCache.get(key);
 assert((a+b)%2===0);
 const out=[iz,iz,iz];
 for(let i=0;i<3;i++){
  // Keep the shared sqrt factors out until the quadratic product.
  let h=iz;
  const inv=div(ONE,pow(R[i],(a+b)/2));
  for(const p of sy[i]){
   const M=p.A[a]*p.B[b];
   if(M)h=ip(h,im(im(iQ(mul(C(M),inv)),p.NQ),p.no[j]));
  }
  for(let u=0;u<3;u++)out[u]=ip(out[u],im(h,rr[i][u]));
 }
 hCache.set(key,out);return out;
}
function qformI(v,M){
 return sumI(v.flatMap((u,i)=>v.map((w,j)=>im(im(u,w),M[i][j]))));
}
const v0=harmonicMoment(0,0,0);
const energy=[qformI(v0.map((v,i)=>iminus(v,iQ(star[i]))),weightsW[0])];
const G44=gpolys(44,18);
for(let j=1;j<=9;j++){
 let s=iz;
 for(let m=0;m<=j;m++) if(G44[2*j][2*m][0]) {
  for(let z=0;z<=m;z++)for(let a=0;a<=2*m-2*z;a++){
   const b=2*m-2*z-a;
   const w=Q(binom(2*m,2*z)*binom(2*m-2*z,a),39n**BigInt(a)*(39n*1457n)**BigInt(b));
   const f=mul(mul(w,G44[2*j][2*m]),moment1(42,2*z));
   if(f[0])s=ip(s,im(iQ(f),qformI(harmonicMoment(a,b,z),weightsW[j])));
  }
 }
 energy.push(s);
}
const total=sumI(energy);
assert(total[1]<iQ(C("1787/1000000000000"))[0],"formal test cost "+(Number(total[1])/Number(F)));
assert(gt(need,mul(C(600000),Q(total[1],F))));
assert(energy.every(v=>v[1]>=0n));
return {
 exact:"pass", gram:[[39,8],[8,39]], kap:num(kap), testDensity:num(testDensity), remainingHeadroom:num(need), population:pop.map(String),
 energy:energy.map(x=>x.map(y=>Number(y)/Number(F))), cost:total.map(y=>Number(y)/Number(F)),
 fiberChecks,maxFiberDegree, shellCorrelations:kk.map(num),
 excluded:shells.map(({negMass,illegalMass,discarded})=>[negMass,illegalMass,discarded].map(num)),
 distinctFiberPolynomials:db.size, costIntervalNumerators:total.map(String), costIntervalDenominator:String(F),
 counts:shells.map(o=>o.pts.map(({k,l,N})=>[k,l,String(N)]))
};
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
