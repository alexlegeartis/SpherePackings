function verifyTriangle(Graw) {
 const ok=(b,x)=>{if(!b)throw Error(x);};
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n), G=Graw.map(r=>r.map(BigInt)), n=48;
 ok(G.length===n&&G.every((r,i)=>r.length===n&&r.every((x,j)=>x===G[j][i])),"Gram");
 const vec=k=>Array.from({length:n},(_,i)=>i===Math.abs(k)-1?BigInt(Math.sign(k)):0n);
 const mul=a=>G.map(r=>dot(r,a));
 const u=vec(1),v=vec(12),x=vec(8),y=vec(-14),z=vec(-37);
 const f=mul(u),g=mul(v);
 const uv=[dot(u,f),dot(u,g),dot(v,g)];
 ok(uv.join(",")==="6,-3,6","literal normal A2");
 const lifts=[x,y,z].map(a=>[dot(a,f),dot(a,g),dot(a,mul(a))]);
 ok(lifts.map(a=>a.join(",")).join(";")==="1,0,6;0,1,6;-1,1,6","exact three contacts");
 const I=Array.from({length:n},(_,i)=>i).filter(i=>i!==7&&i!==13);
 const B=I.map(i=>vec(i+1).map((p,k)=>p-f[i]*x[k]-g[i]*y[k]));
 ok(B.every(t=>!dot(t,f)&&!dot(t,g)),"complete integral section basis");
 function det(A){let a=A.map(r=>r.slice()),last=1n;
  for(let k=0;k<a.length-1;k++){let d=a[k][k];ok(d>0n,"Sylvester");
   for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++){
     let q=a[i][j]*d-a[i][k]*a[k][j];ok(q%last===0n,"Bareiss");a[i][j]=q/last;
   }last=d;
  }
  return a.at(-1).at(-1);
 }
 const H=B.map(s=>B.map(t=>dot(s,mul(t))));ok(det(H)===27n,"period Gram determinant");
 const N=52416000n,M=Array.from({length:4},(_,j)=>{
  let t=N*36n**BigInt(j),q=1n;for(let i=0;i<j;i++){t*=BigInt(2*i+1);q*=BigInt(48+2*i);}
  ok(t%q===0n,"moment");return t/q;
 });
 const u6=36n;const polynomial=M[3]-5n*M[2]+4n*M[1]-2n*u6*(u6-1n)*(u6-4n);
 ok(polynomial%720n===0n,"integer sign slice");
 const s=polynomial/720n,K=N*s/12n;
 ok(s===36848n&&N*s%12n===0n&&K===160952064000n,"exact number of primitive normals");
 ok(K%600n===0n&&K/600n===268253440n,"norm-plane orbit lower bound");
 return {normalGram:[["6","-3"],["-3","6"]],normalDet:"27",periodDet:"27",norm6LiftLabels:lifts.map(a=>a.map(String)),squaredSeparation:"52/9",centerDensity:"13^23/3^(93/2)",moments:M.map(String),partnersAtMinus3:String(s),orientedPairs:String(N*s),primitiveNormals:String(K),orbitLowerBound:String(K/600n)};
}
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
const prior=fs.readFileSync(path.join(__dirname,"../dim47_p48m_20261129/verify.cjs"),"utf8");
const src=prior.match(/const Graw = (\[[\s\S]*?\n\]);/)?.[1];
if(!src)throw Error("missing frozen catalogue matrix marker");
const G=JSON.parse(src.replace(/,\s*(?=\])/g,""));
const hash=crypto.createHash("sha256").update(G.map(row=>row.join(" ")).join("\n")+"\n").digest("hex");
if(hash!=="ba2c5b03052669f765c8004147397904f327405d1fb5365f73473d5721cd2d44")throw Error("catalogue Gram changed");
const r=verifyTriangle(G);
if(JSON.stringify(r)!==JSON.stringify(JSON.parse(fs.readFileSync(path.join(__dirname,"exact-replay.json"),"utf8"))))throw Error("published result mismatch");
console.log(JSON.stringify(r,null,2));
