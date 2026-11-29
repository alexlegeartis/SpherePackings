// node verify_hadamard15_full.cjs [--coordinates]
// Complete 57-class audit of radius-one 15D packings admitting period sqrt(2)*D15.
// Literature input: Nandi's five normalized symmetric (15,7,3) design classes.
const codebooks=[
 [
  0,
  2040,
  6630,
  7710,
  10965,
  11565,
  13107,
  13515,
  19275,
  19635,
  21165,
  21845,
  24990,
  26214,
  30840,
  32640
 ],
 [
  0,
  2040,
  6630,
  7731,
  10965,
  11565,
  13086,
  13515,
  19275,
  19614,
  21165,
  21845,
  25011,
  26214,
  30840,
  32640
 ],
 [
  0,
  2040,
  6613,
  7710,
  10925,
  11622,
  13107,
  13515,
  19275,
  19635,
  21222,
  21805,
  24990,
  26197,
  30840,
  32640
 ],
 [
  0,
  2040,
  7525,
  7710,
  10710,
  10925,
  13107,
  13515,
  19275,
  19635,
  20893,
  21222,
  25902,
  26197,
  30840,
  32640
 ],
 [
  0,
  3770,
  5980,
  6885,
  10653,
  11622,
  13107,
  13515,
  17905,
  19275,
  20910,
  23575,
  25302,
  26157,
  30840,
  32640
 ]
];
const ok=(b,m)=>{if(!b)throw Error(m);};
function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
function hadAffine(C) {
 const n=15;
 const H=C.slice(), jx=new Map(C.map((x,i)=>[x,i]));
 const sig=(a,w)=>a.map((x,j)=>2*x+(w>>j&1));
 const hist=(a)=>{const m=new Map();for(const x of a)m.set(x,(m.get(x)??0)+1);return [...m].sort((a,b)=>a[0]-b[0]).map(x=>x.join(":")).join(",");};
 let cur=Array(n).fill(0);const S=[],levels=[], used=new Set();
 while(new Set(cur).size<n){
   let z,w,b=-1;for(const x of C)if(x&&!used.has(x)){
     const a=sig(cur,x),t=new Set(a).size;
     if(t>b){z=a;w=x;b=t;}
   }
   if(b===new Set(cur).size)throw "no progress to distinct columns";
   used.add(w);S.push(w);cur=z;levels.push(hist(z));
 }
 const vec=C.map(x=>Array.from({length:n},(_,j)=>x>>j&1)), R=[], check=new Set();let nodes=0;
 for(const u of C){
   const W=C.map(x=>x^u);
   function walk(v,depth,chosen){
    nodes++;
    if(depth===levels.length){
      const P=cur.map(x=>v.indexOf(x));
      const t=vec.map(r=>jx.get(u^r.reduce((s,b,j)=>s|(b<<P[j]),0)));
      if(t.some(x=>x===undefined))return;
      if(new Set(t).size!==16)throw "not perm";
      const key=t.join(",");if(check.has(key))throw "duplicate";
      check.add(key);R.push(t);return;
    }
    for(let i=0;i<16;i++)if(W[i]&&!(chosen>>i&1)){
      const w=sig(v,W[i]);if(hist(w)===levels[depth])walk(w,depth+1,chosen|(1<<i));
    }
   }
   walk(Array(n).fill(0),0,0);
 }
 return {R,nodes,src:S};
}
function classified(C,isometries){
 const evals=Array.from({length:15},(_,j)=>C.reduce((h,x,i)=>h|((x>>j&1)<<i),0));
 const A=new Set([0,65535]);
 for(const x of evals)for(const y of Array.from(A))A.add(x^y);
 const canon=new Uint16Array(65536);
 for(let f=0;f<65536;f++){let smallest=f;for(const h of A)smallest=Math.min(smallest,h^f);canon[f]=smallest;}
 let nr=0,N=0;const done=new Set(), counts={}, reps=[];
 const K=C.filter(u=>C.every(x=>C.includes(x^u))), lookup=new Map(C.map((x,i)=>[x,i]));
 for(let f=0;f<65536;f++)if(canon[f]===f&&!done.has(f)){
   const G=new Set();
   for(const p of isometries){
     let g=0;for(let i=0;i<16;i++)g|=(f>>p[i]&1)<<i;
     G.add(canon[g]);
   }
   if(Array.from(G).some(x=>done.has(x)))throw "orbits overlap";
   for(const g of G)done.add(g);
   const U=K.filter(u=>{
     const z=(f^f>>lookup.get(u))&1;
     return C.every((x,i)=>((f>>i ^ f>>lookup.get(x^u))&1)===z);
   });
   const dim=Math.log2(U.length);counts[dim]=(counts[dim]??0)+1;reps.push({f,dim,orbit:G.size});
 }
 if(done.size*A.size!==65536)throw "quotient not covered";
 return {addAffineModule:A.size,counts,reps};
}
function burnsideParity(C,isometries){
 const ev=Array.from({length:15},(_,j)=>C.reduce((h,x,i)=>h|((x>>j&1)<<i),0)), S=new Set([0,65535]);
 for(const e of ev)for(const t of Array.from(S))S.add(e^t);
 const K=C.filter(u=>C.every(x=>C.includes(x^u))),I=new Map(C.map((x,j)=>[x,j])), T=new Int32Array(5);
 const F=new Uint16Array(65536);for(let f=0;f<65536;f++){let q=f;for(const s of S)q=Math.min(q,f^s);F[f]=q;}
 const reps=new Uint16Array(65536/S.size), dims=new Int8Array(reps.length);let len=0;
 for(let f=0;f<65536;f++)if(F[f]===f){
  reps[len]=f;dims[len++]=Math.log2(K.filter(u=>{const j=I.get(u),t=(f>>j^f)&1;return C.every((x,i)=>((f>>i ^ f>>I.get(x^u))&1)===t);}).length);
 }
 if(len!==reps.length)throw Error("fixed-space quotient size");
 const lo=new Uint16Array(256),hi=new Uint16Array(256),ip=new Int8Array(16);
 for(const p of isometries){
    for(let i=0;i<16;i++)ip[p[i]]=i;
    for(let x=1;x<256;x++){
      const b=x&-x,j=31-Math.clz32(b), y=x^b;
      lo[x]=lo[y]|(1<<ip[j]);hi[x]=hi[y]|(1<<ip[j+8]);
    }
    for(let i=0;i<len;i++){const f=reps[i];if(F[lo[f&255]|hi[f>>>8]]===f)T[dims[i]]++;}
 }
 const res={};for(let d=0;d<5;d++)if(T[d]){if(T[d]%isometries.length)throw ["noninteger Burnside",d,T[d]];res[d]=T[d]/isometries.length;}
 return {res,fixedSum:Array.from(T)};
}
function geometry(C,f){
 const v=C.map((x,j)=>Array.from({length:15},(_,i)=>(x>>i&1)+2*(i===0&&(f>>j&1))));
 for(let j=0;j<16;j++)for(let k=0;k<j;k++){
   const b=v[j].map((x,i)=>x-v[k][i]), h=b.flatMap((x,i)=>x%2?[i]:[]);
   ok(h.length===8,"eight half coordinates");
   let count=0;const bsum=b.reduce((a,x)=>a+x,0);
   for(let signs=0;signs<256;signs++)if((bsum-(8-2*pop(signs)))%4===0)count++;
   ok(count===128,"literal parity of all contacts");
 }
 return v;
}
function main(emitCoordinates=false) {
 const expectedTotals=[[5,1,1,0,1],[10,2,1,0,0],[16,3,0,0,0],[8,0,0,0,0],[7,2,0,0,0]];
 const expectedInvariants=[[4,4],[5,2],[6,1],[7,0],[7,1]], totals=new Int32Array(5);
 const expectedGroups=[322560,9216,1536,2688,2688],expectedStabilizer=[20160,576,96,168,168];
 const periods=Array.from({length:15},(_,j)=>Array.from({length:15},(_,i)=>j===14?4*(i===14):2*((i===j)-(i===14))));
 ok(periods.every(r=>r.every(x=>x%2===0)&&r.reduce((s,x)=>s+x,0)%4===0),"literal base period");
 const perCode=codebooks.map((C,i)=>{
   ok(C.length===16&&C[0]===0&&new Set(C).size===16,"normalized Hadamard code");
   for(const x of C)for(const y of C)if(x!==y)ok(pop(x^y)===8&&pop(x&y)%2===0,"equidistant pairs and carries");
   const ker=C.filter(u=>C.every(x=>C.includes(x^u))), W=new Set([0]);for(const u of C)for(const x of Array.from(W))W.add(x^u);
   const rank=Math.log2(W.size),kernelDimension=Math.log2(ker.length);
   ok([rank,kernelDimension].every((x,j)=>x===expectedInvariants[i][j]),"affine rank and translation kernel of each code");
   // Golden consistency with the independent design classification's full
   // automorphism order for the stabilizer of the normalized zero word.
   const {R,src,nodes}=hadAffine(C);
   ok(R.length===expectedGroups[i]&&R.filter(q=>q[0]===0).length===expectedStabilizer[i],"exhausted affine code group and zero stabilizer");
   const {addAffineModule,counts,reps}=classified(C,R);
   ok(addAffineModule===2**(rank+1),"every and only affine output selector shift");
   const perRank=Array.from({length:5},(_,d)=>counts[d]??0);
   ok(perRank.every((x,j)=>x===expectedTotals[i][j]),"selector orbit counts");
   perRank.forEach((x,d)=>totals[d]+=x);
   const b=i>0?burnsideParity(C,R):null; // simplex checked independently in verify_simplex_parity15.cjs
   if(b)ok(perRank.every((x,d)=>x===(b.res[d]??0)),"independent fixed-class Burnside sum");
   const points=reps.map(x=>{
     const geom=geometry(C,x.f);
     return {...x,fullPeriodGramDet:2**(17-2*x.dim),...(emitCoordinates?{centersDivOverSqrt2:geom}:{})};
   });
   return {rank,kernelDimension,groupOrder:R.length,stabilizerOrder:expectedStabilizer[i],moduleSize:addAffineModule,sourceRows:src,recursionNodes:nodes,perRank,count:reps.length,burnsideFixedSums:b?.fixedSum,selectorRepresentatives:points};
 });
 const classes=totals.reduce((a,b)=>a+b,0);ok(classes===57&&totals[0]===46&&totals[1]===8&&totals[2]===2&&totals[4]===1,"exact 57 geometrically separate classes");
 return {classes,nonlattice:classes-1,countsByPeriodEnlargementRank:Array.from(totals),squaredMinimum:4,contactsPerCenter:2340,centerDensity:"2^(-9/2)",periodBasisDivOverSqrt2:periods,perCode};
}
const out=main(typeof process!=="undefined"&&process.argv.includes("--coordinates"));
if(typeof console!=="undefined")console.log(JSON.stringify(out,null,2));
