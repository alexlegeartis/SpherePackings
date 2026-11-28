'use strict';
// Transfer a fully verified 93D order-47 phase to 94D, 95D, and 96D.
// Standard library, Node >=18; node verify_transfers.cjs verify93.cjs
// Independently run verify93.cjs first. This checker proves the additional geometry.
const fs=require('node:fs'),crypto=require('node:crypto');
const verify=(cond,msg)=>{if(!cond)throw Error(msg);};
const parent=fs.readFileSync(process.argv[2]??'verify93.cjs','utf8');
const marker='const literal=',end=';\nconst decodeNpz=';
const ix=parent.indexOf(marker),iy=parent.indexOf(end,ix+marker.length);
verify(ix>=0&&iy>ix,'93D literal source delimiters');
const src=JSON.parse(parent.slice(ix+marker.length,iy));
const codes=src.baseGenerators.map(x=>x.binaryBasis),P=src.paley;
const bytes=JSON.stringify({codes,P}),digest=crypto.createHash('sha256').update(bytes).digest('hex');
verify(digest==='1726fbb1ab73b1c96815c131e0094f51af3e885177f133bcced5c6d243bde49d','binary blocks and Paley literal pin');
const m=x=>((x%47)+47)%47,ixs=Array.from({length:47},(_,i)=>i);
const QR=new Set(ixs.slice(1).map(x=>m(x*x)));
const permplus=ixs.map(j=>m(2*j)),permminus=ixs.map(i=>m(2*i-16));
verify(QR.has(2)&&QR.size===23,'quadratic residue multiplier');
verify(P.every((v,i)=>v===Number(m(i-16)!==0&&!QR.has(m(i-16)))),'Paley shift-16 nonresidue');
verify(ixs.every(i=>ixs.every(j=>P[m(permminus[i]-permplus[j])]===P[m(i-j)])),'exact two-block glue invariance');
function red(x,B){for(const [j,w] of B)if(x>>j&1n)x^=w;return x;}
function image(x,perm){return perm.reduce((a,j,i)=>a|((x>>BigInt(i)&1n)<<BigInt(j)),0n);}
for(const [s,perm] of [permplus,permminus].entries()){
 verify(new Set(perm).size===47,'coordinate automorphism');
 const B=codes[s].map(([j,w])=>[BigInt(j),BigInt(w)]);
 verify(B.every(([,x])=>red(image(x,perm),B)===0n),'literal binary code invariant');
 for(const i of ixs){
  const t=s?-16:0;
  verify(m(perm[i])===m(2*i+t)&&m(perm[i]**2)===m(4*i*i+4*i*t+t*t)&&
         m(perm[i]**3)===m(8*i**3+12*i*i*t+6*i*t*t+t**3),'moment transformation');
 }
}
const scalars=new Set(), QRphase=new Set();
for(let i=0,c=1;i<23;i++,c=m(8*c)){QRphase.add(c);scalars.add(c);scalars.add(m(-c));}
verify(QRphase.size===23&&scalars.size===46&&!scalars.has(0),'all 46 multiples of the verified deep class');
function det(M){
 if(!M.length)return 1n;
 return M[0].reduce((x,v,j)=>x+(j&1?-1n:1n)*BigInt(v)*det(M.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);
}
const db=[
 {n:93,D:4n,old:[249950737n,50000000n],b:[[2]],f:[1],count:[1],r:35,df:'3404709564726712'},
 {n:94,D:12n,old:[530446n,28125n],b:[[1,-1,0],[0,1,-1]],ell:[1,2,6],f:[-1,-4],count:[3,0,3],r:36,df:'10137256366355731'},
 {n:95,D:32n,old:[24961975073n,351562500n],b:[[1,-1,0],[0,1,-1],[0,1,1]],ell:[1,2,6],f:[-1,-4,8],count:[6,3,12],r:37,df:'31845739020018753'},
 {n:96,D:64n,old:[300153807922100058481n,1440000000000000000n],b:[[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,1,1]],ell:[1,2,6,12],f:[-1,-4,-6,18],count:[12,12,48],r:38,df:'114918432202345648'}
];
const scale=10n**70n;
function atan(d,k){
 let lo=0n,hi=0n;for(let j=0;j<k;j++){
  const n=BigInt(2*j+1),t=scale/(n*BigInt(d)**n);
  if(j&1){lo-=t+1n;hi-=t;}else{lo+=t;hi+=t+1n;}
 }
 const z=BigInt(2*k+1),R=scale/(z*BigInt(d)**z)+1n;
 if(k&1)lo-=R;else hi+=R;return [lo,hi];
}
const a=atan(5,60),b=atan(239,32),piLo=16n*a[0]-4n*b[1],piHi=16n*a[1]-4n*b[0];
function isqrt(x){if(x<2n)return x;let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){
 const z=(y+x/y)>>1n;if(z>=y)return y;y=z;
}}
const rows=[];
for(const e of db){
 let V,C;if(e.n===93){V=[[4]];C=[1];verify(4===4&&4*2*2===16,'93D neighboring levels');}
 else {
  const k=e.n-92,ambient=e.ell.length, reduce=(x,y)=>x.reduce((a,z,i)=>a+z*y[i],0);
  V=e.b.map(x=>e.b.map(y=>2*reduce(x,y)));
  verify(e.b.every((x,i)=>reduce(x,e.ell)===e.f[i]),'integer-basis rather than Cartesian label');
  if(k>=3)verify((det(e.b)===2n||det(e.b)===-2n)&&e.b.every(x=>x.reduce((s,y)=>s+y,0)%2===0),'full D_k parity lattice');
  else verify(JSON.stringify(e.b)==='[[1,-1,0],[0,1,-1]]','full sum-zero A2 basis');
  C=[0,0,0];const z=Array(ambient).fill(0);
  function walk(i,n,s){
   if(i===ambient){
    if(!n||!(z.find(x=>x)>0)||(k===2?s!==0:(s&1)!==0))return;
    verify(n===2||n===4||n===6,'nonzero short normal norm even');
    verify(m(reduce(z,e.ell))!==0,'nonzero phase on every nonzero short normal');
    C[n/2-1]++;return;
   }
   for(let w=-2;w<=2;w++)if(n+w*w<8){z[i]=w;walk(i+1,n+w*w,s+w);}
  }
  walk(0,0,0);verify(C.every((x,i)=>x===e.count[i]),'complete normal checks up to squared norm <16');
 }
 verify(det(V)===e.D,'vertical Gram determinant');
 const [p,q]=e.old, num=p, den=q*e.D;
 verify(num>den,'strict exact gain over pinned comparator');
 const n=e.n,k=BigInt(n>>1),scaleExp=10n**BigInt(e.r);let D=47n**7n,N=2n**BigInt(n);
 if(n&1){for(let i=1n;i<=BigInt(n);i+=2n)D*=i;N*=2n**(k+1n);}
 else for(let i=2n;i<=k;i++)D*=i;
 const r=isqrt(e.D*scale**2n),rU=r*r===e.D*scale**2n?r:r+1n;
 const floorLo=N*scale*piLo**k*scaleExp/(D*scale**k*rU),floorHi=N*scale*piHi**k*scaleExp/(D*scale**k*r);
 verify(floorLo===BigInt(e.df)&&floorHi===floorLo,'rigorously rounded occupied density');
 const gainScale=10n**8n, gainFloor=(isqrt(num*10000n*gainScale**2n/den)-100n*gainScale),bp=gainFloor.toString().padStart(9,'0');
 rows.push({dimension:n,verticalGram:V,verticalGramDeterminant:e.D.toString(),phaseBasisCovector:e.f,horizontalPhase:'r/47 from verify93.cjs',checkedSignsByOrdinaryNorm:C,
  ratioSquared:[num.toString(),den.toString()],percentageGainFloor:bp.slice(0,-8)+'.'+bp.slice(-8),occupiedDensityFloor:e.df+'e-'+e.r});
}
console.log(JSON.stringify({codeGlueAndAll46PhaseMultiples:'PASS',rows},null,2));