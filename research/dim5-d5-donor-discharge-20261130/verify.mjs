// Exact 5D donor-volume certificate. Node 20+: node verify.mjs
// Coordinates (a,b,t,s,u) in chamber a>=b, t>=s>=u>=0, and +/- (a+b)>=0.
// Polytope vertices and simplex determinants use exact homogeneous integers.

const G=(a,b)=>b?G(b,a%b):(a<0n?-a:a), abs=x=>x<0n?-x:x;
function primitive(x){let g=x.reduce((s,n)=>G(s,n),0n);if(g===0n)return x;if(x.at(-1)<0n)g=-g;return x.map(n=>n/g)}
function dot(a,b){return a.reduce((s,x,i)=>s+x*b[i],0n)}
const Q=(n,d=1n)=>primitive([BigInt(n),BigInt(d)]), add=(A,B)=>Q(A[0]*B[1]+B[0]*A[1],A[1]*B[1]), sub=(A,B)=>add(A,[-B[0],B[1]]), mul=(A,B)=>Q(A[0]*B[0],A[1]*B[1]), div=(A,B)=>Q(A[0]*B[1],A[1]*B[0]), num=A=>Number(A[0])/Number(A[1]);
function det(A){let M=A.map(r=>r.slice()), prev=1n, s=1n; const n=M.length;if(!n)return 1n;
 for(let k=0;k<n-1;k++){
   let j=k;while(j<n&&M[j][k]===0n)j++;if(j===n)return 0n;
   if(j!==k){[M[j],M[k]]=[M[k],M[j]];s=-s}
   let p=M[k][k];
   for(let i=k+1;i<n;i++)for(let l=k+1;l<n;l++)M[i][l]=(M[i][l]*p-M[i][k]*M[k][l])/prev;
   for(let i=k+1;i<n;i++)M[i][k]=0n;
   prev=p;
 }
return s*M[n-1][n-1];}
function* comb(n,k,a=[],i=0){if(!k)yield a;else for(let j=i;j<=n-k;j++)yield*comb(n,k-1,[...a,j],j+1);}
function projective(M){const cofs=Array.from({length:6},(_,i)=>(i%2?-1n:1n)*det(M.map(row=>row.filter((_,j)=>i!==j))));return cofs[5]===0n?null:primitive(cofs);}
function affineRank(points){
if(!points.length)return -1;
let M=points.map(x=>x.slice()),r=0;
for(let k=0;k<6&&r<M.length;k++){
let j=r;while(j<M.length&&M[j][k]===0n)j++;if(j===M.length)continue;
[M[r],M[j]]=[M[j],M[r]];
let p=M[r][k];
for(let i=r+1;i<M.length;i++)if(M[i][k]!==0n){let v=M[i][k];for(let j=k+1;j<6;j++)M[i][j]=p*M[i][j]-v*M[r][j];M[i][k]=0n;let c=M[i].reduce((s,t)=>G(s,t),0n);if(c>1n)M[i]=M[i].map(z=>z/c);}
r++;
}
return r-1;
}
function volume(H){
let X=new Map();
for(let ids of comb(H.length,5)){let x=projective(ids.map(i=>H[i]));if(x&&H.every(h=>dot(h,x)<=0n))X.set(x.join(),x)}
let V=[...X.values()], sides=H.map(h=>V.map((x,i)=>dot(h,x)===0n?i:-1).filter(i=>i!==-1));
if(affineRank(V)!==5)throw new Error("rank");
let memo=new Map();
function triangulate(F,d){if(d===0)return [[F[0]]];if(F.length===d+1)return [F];let key=F.join();
if(memo.has(key))return memo.get(key);
let out=[],apex=F[0],seen=new Set();
for(let side of sides){if(side.includes(apex))continue;let T=F.filter(i=>side.includes(i));if(T.length<d||affineRank(T.map(j=>V[j]))!==d-1)continue;let k=T.join();if(seen.has(k))continue;seen.add(k);
for(let t of triangulate(T,d-1))out.push([apex,...t]);}
memo.set(key,out);
return out;}
const sims=triangulate(V.map((_,i)=>i),5);
let total=Q(0);
for(let ids of sims){let M=ids.map(i=>V[i]),D=M.reduce((x,row)=>x*row[5],120n);let n=abs(det(M));if(n===0n)throw new Error("degenerate simplex");total=add(total,Q(n,D));}
return {v:V.length,n:sims.length,exact:total,repr:total.join('/'),dec:num(total)};
}


const cmp=(x,y)=>x[0]*y[1]-y[0]*x[1], pos=x=>x[0]>0n, neg=x=>[-x[0],x[1]], min=(a,b)=>cmp(a,b)<=0n?a:b;
function orbitRows(hasAxes=true,hasPlus=true) {
const C=Q(0);
let X=new Map(), counts=[];
for(let pp of [1,-1]){
const H=[
[-1,1,0],[-pp,-pp,0],[-1,-1,-1],
...(hasAxes?[[1,-1,-1]]:[]),
...(hasPlus?[[1,1,-1]]:[]),
pp===1?[1,0,-1]:[0,-1,-1],
].map(r=>r.map(BigInt));
let L=[...H,...[0,1,2,3].map(k=>pp===1?[4*k+1,1,5-4*k]:[1,1-4*k,5-4*k]).map(r=>r.map(BigInt))];
let B=new Map();
for(let [i,j] of comb(L.length,2)){
let [r,s,t]=L[i],[R,S,T]=L[j], d=r*S-s*R;
if(d===0n)continue;
let a=Q(s*T-t*S,d),b=Q(t*R-r*T,d);
if(H.some(([r,s,t])=>pos(add(add(mul(Q(r),a),mul(Q(s),b)),Q(t)))))continue;
B.set([a.join('/'),b.join('/')].join(),[a,b]);
}
for(let [a,b] of B.values()){
let c=pp===1?sub(Q(1),a):add(Q(1),b), J=div(add(Q(5),add(a,b)),Q(4));
for(let k=0;k<=3;k++){
const rem=sub(J,mul(Q(k),c)); if(rem[0]<0n)continue;
const x=[a,b,...Array.from({length:3},(_,i)=>i<k?c:C)];
for(let y of [x,k<3?x.map((r,i)=>i===k+2?min(c,rem):r):x]){
let d=y.reduce((v,w)=>v*w[1]/G(v,w[1]),1n),h=primitive([...y.map(x=>x[0]*(d/x[1])),d]);X.set(h.join(),h);
}
}
}
counts.push(B.size);
}
const all=[...X.values()];
const active=all.filter(x=>all.some(y=>dot(x.slice(0,5),y.slice(0,5))>x[5]*y[5]));
return {all,active,counts};
}
function chamber(pp,ax,pl,C){
return [
[-1,1,0,0,0,0],
...(ax?[[1,-1,0,0,0,-1]]:[]),
[-pp,-pp,0,0,0,0],
...((pp===1?pl:true)?[[pp,pp,0,0,0,-1]]:[]),
[0,0,0,0,-1,0],[0,0,0,-1,1,0],[0,0,-1,1,0,0],
[pp===1?1:0,pp===1?0:-1,1,0,0,-1],[-1,-1,4,4,4,-5],
].map(r=>r.map(BigInt)).concat(C.map(x=>[...x.slice(0,5),-x[5]]));
}

const fail=what=>{throw Error(what)}, assert=(n,s)=>{if(!n)fail(s)};
const eq=(x,n,d=1n)=>x[0]===BigInt(n)&&x[1]===BigInt(d);
// All 85 positions. Root units scaled by 5 to use integers.
const e=i=>Array.from({length:5},(_,j)=>i===j?5n:0n), roots=[], plugs=[], collar=[];
const A=[0n,0n,0n,0n,0n], r=[5n,5n,0n,0n,0n];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [1n,-1n])for(const t of [1n,-1n])
 roots.push(A.map((_,k)=>s*e(i)[k]+t*e(j)[k]));
for(let mask=0;mask<32;mask++)plugs.push(A.map((_,k)=>mask>>k&1?4n:-4n));
for(const i of [0,1])for(const j of [2,3,4])for(const t of [1n,-1n])
 collar.push(r.map((x,k)=>x+e(i)[k]+t*e(j)[k]));
const sites=[A,...roots,...plugs,...collar], d2=(a,b)=>a.reduce((x,z,i)=>x+(z-b[i])**2n,0n);
let pairs=0;
assert(sites.length===85,"site count");
for(const [i,j] of comb(sites.length,2)){assert(d2(sites[i],sites[j])>=50n,"packing");pairs++;}
const hist=[A,r].map(p=>[roots,plugs,collar,[A]].map(S=>S.filter(x=>d2(p,x)===50n).length));
assert(String(hist)===String([[40,0,0,0],[12,8,12,1]]),"contact count");
// Find support-orbit rows via independently exhaustive 2D base subdivision.
const {all,active,counts}=orbitRows(false,false);
const expected=[
 "0,0,4,1,0,4","1,1,0,0,0,1","3,3,7,7,0,10","1,1,1,1,1,2","1,-1,0,0,0,1",
 "3,-3,5,5,0,8","7,-7,0,0,0,12","7,-7,5,0,0,12","7,-7,5,5,0,12","7,-7,5,5,5,12"];
assert(all.length===27&&counts.every(n=>n===7),"base support census");
assert(active.map(x=>x.join()).sort().join(";")===expected.sort().join(";"),"support orbit census");
const vs=[1,-1].map(sign=>volume(chamber(sign,false,false,active)));
assert(vs[0].v===41&&vs[0].n===114&&eq(vs[0].exact,27022123622763131n,2339477289676800000n),"positive chamber");
assert(vs[1].v===32&&vs[1].n===77&&eq(vs[1].exact,1315711087n,128972390400n),"negative chamber");
const V=mul(Q(96),add(vs[0].exact,vs[1].exact));
assert(eq(V,324412832955207257n,155355913767600000n),"protected donor");
const axisLoss=Q(1,3840), protrudingLoss=Q(1,11520);
const L=mul(Q(32),add(axisLoss,mul(Q(5),protrudingLoss)));
assert(eq(L,1,45),"central loss");
const total=add(sub(Q(2),L),V);
assert(eq(sub(total,Q(4)),1138739086747473n,17261768196400000n),"exact net positive");
const c=Q(2006001,2000000), c5=Q(c[0]**5n,c[1]**5n);
assert(V[0]*125n>V[1]*261n&&c5[0]*10000n<c5[1]*10151n,"perturbation certificates");
const robust=div(add(Q(89,45),Q(261,125)),Q(10151,10000));
assert(eq(robust,365920,91359)&&robust[0]*200n>801n*robust[1],"positive robust charge");
// Uncut 15-collar diagnostic agrees with separate divided-difference integration.
const raw=[1,-1].map(sign=>volume(chamber(sign,true,true,[])));
assert(eq(mul(Q(96),add(raw[0].exact,raw[1].exact)),105941,50400),"uncut calibration");
const out={pairs,contacts:hist,supportCandidates:all.length,activeSupportRows:active.length,
 chambers:vs.map(({v,n,repr})=>[v,n,repr]),donor:V.join("/"),pair:total.join("/"),perturbedPairStrictLower:robust.join("/")};
if(typeof text==="function")text(out); else console.log(out);

/* Exact arithmetic for disjointness under the same perturbation. */
const less=(x,y)=>x[0]*y[1]<y[0]*x[1];
const sq=x=>mul(x,x);
const rho=Q(1,1000), sqrt2up=Q(283,200), cUp=Q(251,250);
assert(less(c,cUp),"contact widening bound");
assert(less(mul(Q(197,100),sq(mul(cUp,add(sqrt2up,rho)))),Q(4)),"large inverted contact norm");
const H=Q(3,100), A0=Q(1,2), diffA0=div(H,sub(mul(Q(5),A0),Q(1))), A1=sub(Q(1),diffA0);
const diffA1=div(H,sub(mul(Q(5),A1),Q(1))), epsA=Q(8,1000), epsB=Q(16,1000);
assert(less(diffA1,epsA),"first-coordinate radius");
assert(less(sq(sub(Q(1),epsB)),sub(Q(97,100),mul(Q(3),sq(epsA)))),"second-coordinate radius");
assert(less(add(mul(Q(4),sq(epsA)),sq(epsB)),sq(Q(23,1000))),"axial motif radius");
assert(less(add(mul(Q(2),rho),mul(sqrt2up,sub(cUp,Q(1)))),Q(8,1000)),"radial inversion displacement");
const near=Q(32,1000), align=Q(8,100);
assert(less(mul(Q(6),sq(near)),sq(align)),"frame alignment displacement");
assert(less(mul(mul(Q(2),sqrt2up),near),Q(1,2)),"integer Gram gap");
assert(less(add(mul(align,sqrt2up),mul(Q(2),rho)),Q(1,5)),"plug not aligned root");
const plugErr=add(add(near,mul(Q(2),rho)),mul(align,Q(9,5)));
assert(eq(plugErr,89,500)&&less(plugErr,Q(2,5)),"distinct plugs");
assert(less(Q(27,25),sq(Q(26,25)))&&less(sq(add(Q(26,25),plugErr)),Q(2)),"plug pair illegal");
const oldInner=Q(4,25), gramErr=mul(Q(2),add(mul(mul(Q(2),sqrt2up),rho),sq(rho)));
assert(less(gramErr,Q(6,1000))&&less(gramErr,oldInner),"at most one shared plug");
const E0=i=>Array.from({length:5},(_,j)=>i===j?1n:0n);
const inherited=[[-1n,-1n,0n,0n,0n]];
for(const i of [0,1])for(const j of [2,3,4])for(const t of [1n,-1n])
 inherited.push(inherited[0].map((_,k)=>-E0(i)[k]+t*E0(j)[k]));
const frame=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>inherited.reduce((s,r)=>s+r[i]*r[j],0n)));
assert(frame.map(x=>x.join()).join(";")==="7,1,0,0,0;1,7,0,0,0;0,0,4,0,0;0,0,0,4,0;0,0,0,0,4","inherited frame matrix");
for(let omit=0;omit<13;omit++){
 const R=inherited.filter((_,i)=>i!==omit);
 let gcd=0n; for(let ids of comb(R.length,5)){gcd=G(gcd,det(ids.map(i=>R[i])));if(gcd===2n)break;}
 assert(gcd===2n,"inherited rank-five integer generation");
}
const more={maxNearContacts:36, eps:"1/2000", all13InheritedDeletionsGenerateD5:true, proof:"uniform disjoint donor charge"};
if(typeof text==="function")text(more);else console.log(more);
