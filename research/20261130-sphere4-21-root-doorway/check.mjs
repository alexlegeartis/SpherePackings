import assert from "node:assert/strict";

// Only exact integer/fraction comparisons prove signs. Decimal displays are diagnostics.
const I=1000000n;
const r=x=>{
 let s=String(x), n=1n;if(s.startsWith("-")) {n=-1n;s=s.slice(1);}
 const [a,b=""]=s.split(".");
 return [n*BigInt((a||"0")+b),10n**BigInt(b.length)];
};
const ad=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]];
const ng=a=>[-a[0],a[1]];
const sb=(a,b)=>ad(a,ng(b));
const ml=(a,b)=>[a[0]*b[0],a[1]*b[1]];
const dv=(a,b)=>{assert(b[0]!==0n);return b[0]>0n?[a[0]*b[1],a[1]*b[0]]:[-a[0]*b[1],-a[1]*b[0]];};
const sq=a=>ml(a,a), gt=(a,b)=>a[0]*b[1]>a[1]*b[0], lt=(a,b)=>gt(b,a);
const fm=x=>Number(x[0])/Number(x[1]);
const min=(a,b)=>lt(a,b)?a:b, max=(a,b)=>gt(a,b)?a:b;
const sum=(...a)=>a.reduce(ad,r(0));
const dot=(a,b)=>a.reduce((t,x,i)=>t+x*b[i],0n);
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){const z=a%b;a=b;b=z;}return a;};
const asRow=(v,x)=>{const [a,b]=r(x);assert(I%b===0n);return [v.map(BigInt),a*(I/b)];};
const d3=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
function det(x) {
 let d=0n;
 for(let i=0;i<4;i++){
  if(x[0][i]===0n)continue;
  const q=x.slice(1).map(row=>row.filter((_,j)=>j!==i));
  d+=(i%2?-1n:1n)*x[0][i]*d3(...q);
 }
 return d;
}
function vertices(L){
 const z=new Map(), m=L.length;
 for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++)for(let d=c+1;d<m;d++){
  const V=[L[a],L[b],L[c],L[d]], A=V.map(z=>z[0]), D=det(A);
  if(D===0n)continue;
  let div=D*I, num=A[0].map((_,j)=>det(A.map((v,i)=>v.map((x,k)=>j===k?V[i][1]:x))));
  if(div<0n){div=-div;num=num.map(x=>-x);}
  if(!L.every(([v,c])=>dot(v,num)*I<=c*div))continue;
  const u=num.reduce(gcd,div); num=num.map(v=>v/u);div/=u;
  z.set(num.join(",")+"/"+div,[num,div]);
 }
 return [...z.values()];
}
const inp=(x,y)=>[dot(x[0],y[0]),x[1]*y[1]];
const n2=x=>inp(x,x), ti=(x,v)=>[dot(x[0],v),x[1]];
const G=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 for(const u of [-1,1])for(const v of [-1,1]){
  if(i===0&&u===1&&v===1)continue;
  const q=[0,0,0,0];q[i]=u;q[j]=v;G.push(asRow(q,1));
 }
assert(G.length===21);
const eta=r(".03182"), negSize=r(".01605"), c=sb(r(1),negSize);
const nMin=sb(r(2),eta);
assert(gt(dv(r(8),sq(r("2.0161"))),nMin));
assert(lt(sq(c),sb(r(1),eta))); // axial lower via tangential norm <= 1
const steps=[[".06525",".09757"],[".05212",".07868"],[".05151",".07784"],[".05148",".0778"]];
let tBound=dv(ml(r(4),negSize),c);
for(const [u,v] of steps){
 const s=r(u), m=r(v);
 assert(lt(tBound,s));
 const high=sb(nMin,sq(ad(r(1),s)));
 assert(gt(high,max(r(".75"),sum(sq(sb(r(1),m)),ml(r(2),sq(m))))));
 tBound=sb(dv(ad(r(1),ml(ml(r(2),negSize),ad(r(1),m))),c),r(1));
}
const s=r(".05148"), m=r(".0778"), rho=r(".026315"), u=sb(r(1),m);
assert(lt(dv(sum(eta,sq(s),ml(r(3),sq(m))),r(2)),rho));
assert(gt(sb(sum(sq(c),sq(u)),ml(r(2),sq(m))),r(1))); // same-wing near sites cannot coexist

const W=vertices([...G,asRow([-1,0,0,0],"-.98395"),asRow([1,0,0,0],"1.05148"),asRow([0,-1,0,0],"-.9222"),asRow([-1,-1,0,0],"-1.973685")]);
const X=vertices([...G,asRow([-1,-1,0,0],"-1.087")]);
assert(W.length===14&&X.length===10);
let pmin=r(2);
for(const x of W)for(const y of X)pmin=min(pmin,inp(x,y));
assert(gt(pmin,r("1.00167")));
assert(!gt(pmin,r("1.0016709625"))&&!lt(pmin,r("1.0016709625")));

const Cp=[...G,asRow([1,1,0,0],"1.087"),asRow([1,0,1,0],"1.087")];
const P=vertices(Cp), Pt=vertices([...Cp,asRow([1,0,0,1],"1.5335")]);
const axial=[1n,0n,0n,1n], t=r("1.5335"), k=r(".708"), delta=r(".087");
assert(P.length===35&&Pt.length>=1);
let mmax=r(0), perMargin=null;
for(const v of Pt)mmax=max(mmax,n2(v));
assert(!gt(mmax,r("1.33277675"))&&!lt(mmax,r("1.33277675")));
assert(lt(mmax,dv(r(4),r(3))));
for(const v of P) {
 const z=ti(v,axial), L=ad(ml(k,sb(r(2),z)),delta);
 assert(!gt(z,r(2))&&gt(L,r(0)));
 const err=sb(sq(L),sb(n2(v),dv(sq(z),r(2))));
 assert(!lt(err,r(0)));
 perMargin=perMargin===null?err:min(perMargin,err);
}
const dotLow=sb(dv(sq(t),r(2)),sq(ad(ml(k,sb(r(2),t)),delta)));
assert(gt(dotLow,r("1.00168"))); // every two residual squared-cut candidates are incompatible

// Open neighborhood: nominal anchors may move <= 0.00005 in coordinates scaled by 1/sqrt(2).
const eps=r(".00005"), fac=ad(r(1),ml(r(3),eps));
assert(lt(ad(ml(r(2),r("1.415")),dv(eps,r(2))),r(3))&&gt(sq(r("1.415")),r(2)));
assert(gt(dv(r(8),ml(sq(r("2.0157")),sq(fac))),nMin));
const robustFar=dv(dv(r(4),r(3)),sq(fac));
assert(gt(robustFar,mmax));

// Concrete real countercontrol. Four added sites have exact squared radius s in scaled coordinates.
const sf=dv(r(17),r(6)), af2=dv(r(85),r(64));
assert(!gt(af2,sb(sf,dv(ml(r(3),sq(sf)),r(16))))&&!lt(af2,sb(sf,dv(ml(r(3),sq(sf)),r(16)))));
assert(gt(sf,r(2))&&lt(sf,r(3)));
assert(lt(af2,sq(dv(ml(r(5),sf),r(12)))));
assert(gt(dv(sq(sf),r(4)),r(2)));

// Certify T > 8.04 for the countercontrol in physical radius-one coordinates.
const Rlo=r("1.224"), Rhi=r("1.225"), piHi=dv(r(22),r(7)), piLo=r("3.14");
assert(lt(sq(Rlo),r("1.5"))&&gt(sq(Rhi),r("1.5")));
assert(gt(sq(r("1.57")),ml(r(2),Rhi))&&gt(sq(r(".475")),r(".225")));
assert(gt(dv(sf,r(2)),sq(r("1.19")))&&gt(sq(r(".188")),r(".035")));
const coefficient=ml(dv(ml(r(8),piHi),r(15)),ml(ml(r(2),Rhi),r("1.57")));
const C0=ml(ml(coefficient,ml(sq(r(".225")),r(".475"))),sb(r(1),dv(ml(r(5),r(".224")),ml(r(14),Rhi))));
const Cf=ml(coefficient,ml(sq(r(".035")),r(".188")));
assert(lt(C0,r(".145"))&&lt(Cf,r(".0016")));
const farVolume=sb(dv(ml(r(9),sq(piLo)),r(8)),sum(ml(r(21),r(".145")),ml(r(4),r(".0016"))));
assert(gt(farVolume,r("8.04")));
console.log(JSON.stringify({cuts:{W:W.length,X:X.length,P:P.length,Pt:Pt.length},bilinearMin:fm(pmin),clippedMaxSq:fm(mmax),perpendicularMargin:fm(perMargin),residualPairLower:fm(dotLow),outerNormSqAfterPerturbation:fm(robustFar),fourFarMutualMinSq:fm(dv(sq(sf),r(4))),fourFarTLower:fm(farVolume),exact:"pass"}));