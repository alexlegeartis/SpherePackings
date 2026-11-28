#!/usr/bin/env node

const fs=require("node:fs"),crypto=require("node:crypto"),assert=require("node:assert/strict");
function pin(f,d){const b=fs.readFileSync(f);assert.equal(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex"),d);return b;}
const decodeNpz=(function(B64){
const b=Uint8Array.from(Buffer.from(B64.replace(/\s/g,""),"base64")), dv=new DataView(b.buffer);
const str=(b,l,h)=>Array.from(b.slice(l,h),x=>String.fromCharCode(x)).join("");
function inflate(a,dsize){
 let p=0,o=new Uint8Array(dsize),k=0;
 function take(n){let v=0;for(let i=0;i<n;i++,p++)v|=(a[p>>3]>>(p&7)&1)<<i; return v;}
 function make(L){
  const ys=Array(16).fill(0),ns=ys.slice(), D=new Map();
  for(let l of L)if(l)ys[l]++;
  for(let l=1;l<16;l++)ns[l]=(ns[l-1]+ys[l-1])<<1;
  for(let i=0;i<L.length;i++){let l=L[i];if(l)D.set((1<<l)|ns[l]++,i);}
  return D;
 }
 function sym(D){let c=1;for(let i=0;i<15;i++){c=(c<<1)|take(1);if(D.has(c))return D.get(c);}throw Error("Huffman");}
 const L0=Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8), D0=Array(32).fill(5);
 const bo=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
 const be=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
 const doff=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
 const oe=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 for(let f=0;!f;){
  f=take(1);const type=take(2);
  if(type===0){p=(p+7)&~7;let n=take(16),c=take(16);if((n^c)!==65535)throw Error("stored");while(n--)o[k++]=take(8);continue;}
  let L=L0,D=D0;
  if(type===2){
   const nl=take(5)+257,nd=take(5)+1,nc=take(4)+4,C=Array(19).fill(0),ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
   for(let i=0;i<nc;i++)C[ord[i]]=take(3);
   const R=make(C),q=[];
   while(q.length<nl+nd){let x=sym(R);if(x<16)q.push(x);else{let n=x===16?take(2)+3:x===17?take(3)+3:take(7)+11;let v=x===16?q.at(-1):0;while(n--)q.push(v);}}
   L=q.slice(0,nl);D=q.slice(nl);
  }else if(type!==1)throw Error("block");
  const Lh=make(L),Dh=make(D);
  for(;;){let x=sym(Lh);if(x<256)o[k++]=x;else if(x===256)break;else{let n=bo[x-257]+take(be[x-257]),y=sym(Dh),d=doff[y]+take(oe[y]);if(d>k)throw Error("distance");while(n--){o[k]=o[k-d];k++;}}}
 }
 if(k!==dsize)throw Error("size "+k+" "+dsize);
return o;
}
let out={};
for(let i=0;i+46<b.length;i++)if(dv.getUint32(i,true)===0x02014b50){
 let nl=dv.getUint16(i+28,true),ps=dv.getUint32(i+42,true),name=str(b,i+46,i+46+nl),cs=dv.getUint32(i+20,true),ds=dv.getUint32(i+24,true),data=ps+30+dv.getUint16(ps+26,true)+dv.getUint16(ps+28,true);
 let v=inflate(b.slice(data,data+cs),ds),w=new DataView(v.buffer);
 let re=v[6]===1?10:12, he=re+(re===10?w.getUint16(8,true):w.getUint32(8,true)),st=str(v,re,he);
 const shape=st.match(/'shape': \(([^)]*)\)/)?.[1].match(/\d+/g)?.map(Number);
 const d=st.match(/'descr': '([^']*)'/)?.[1]; let z=[];
 if(/^<i[1248]$/.test(d)){let k=+d[2];for(let j=he;j<v.length;j+=k)z.push(k===8?Number(w.getBigInt64(j,true)):k===4?w.getInt32(j,true):k===2?w.getInt16(j,true):w.getInt8(j));}
 else if(/^\|u1$/.test(d))z=[...v.slice(he)];
 out[name]={st,shape,d,z};
 i+=45+nl+dv.getUint16(i+30,true)+dv.getUint16(i+32,true);
}
return out;
});

const recoverIsometries=(function(data,un){
const {G,Y}=data,n=56,p=65521,fp=29,q=841;const mod=(x,m)=>((x%m)+m)%m, pp=x=>mod(x,p), mm=x=>mod(x,fp);
const I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),tr=x=>x[0].map((_,j)=>x.map(r=>r[j]));
function prod(a,b){const c=tr(b);return a.map(r=>c.map(v=>r.reduce((s,x,i)=>{let a=x*v[i],b=s+a;if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b))throw Error('exact input arithmetic');return b;},0)));}
const pm=(a,b)=>prod(a,b).map(r=>r.map(pp));const eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
function powm(a,k){let r=1;for(;k;k>>=1,a=pp(a*a))if(k&1)r=pp(a*r);return r;}
function inv(x){let m=x.length,A=x.map((r,i)=>r.map(pp).concat(I[i]));for(let j=0;j<m;j++){let r=j;while(!A[r][j])r++;[A[r],A[j]]=[A[j],A[r]];let z=powm(A[j][j],p-2);for(let k=j;k<2*m;k++)A[j][k]=pp(A[j][k]*z);for(let k=0;k<m;k++)if(k!==j&&A[k][j]){let c=A[k][j];for(let l=j;l<2*m;l++)A[k][l]=pp(A[k][l]-c*A[j][l]);}}return A.map(r=>r.slice(m));}
const gi=inv(G),idx=[],D=[];
for(let i=0;i<Y.length&&idx.length<n;i++){
 let v=Y[i].map(pp);for(let [j,u] of D)if(v[j]){const z=v[j];for(let k=j;k<n;k++)v[k]=pp(v[k]-z*u[k]);}
 let j=v.findIndex(Boolean);if(j<0)continue;let z=powm(v[j],p-2);v=v.map(x=>pp(x*z));D.push([j,v]);idx.push(i);
}
if(idx.length!==n)throw Error("Y rank");
const B=idx.map(i=>Y[i]),BInv=inv(B);
const X=new Uint16Array(q*q),Z=new Uint16Array(q*q),Neg=new Uint16Array(q),Iv=new Uint16Array(q),Con=new Uint16Array(q);
for(let x=0;x<q;x++){let a=x%fp,b=x/fp|0;Neg[x]=mm(-a)+fp*mm(-b);Con[x]=a+fp*mm(-b);for(let y=0;y<q;y++){const c=y%fp,d=y/fp|0;X[x*q+y]=mm(a*c+2*b*d)+fp*mm(a*d+b*c);Z[x*q+y]=mm(a+c)+fp*mm(b+d);if(X[x*q+y]===1)Iv[x]=y;}}
const add=(a,b)=>Z[a*q+b],mul=(a,b)=>X[a*q+b],neg=a=>Neg[a],sub=(a,b)=>add(a,neg(b)), conj=a=>Con[a];
const trim=a=>{while(a.length>0&&!a.at(-1))a.pop();return a;};
const padd=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>sub(a[i]||0,b[i]||0)));
function ppow(a,k){
 let z=[1];while(k--){
  let t=Array(z.length+1).fill(0);for(let i=0;i<z.length;i++){t[i]=add(t[i],mul(a[0],z[i]));t[i+1]=add(t[i+1],mul(a[1],z[i]));}z=t;
 }
 return trim(z);
}
function gcd(a,b){
 while(b.length){let m=b.length-1,v=Iv[b[m]];let r=a.slice();
  while(r.length>=b.length){let u=r.length-1-m,z=mul(v,r.at(-1));for(let j=0;j<=m;j++)r[u+j]=sub(r[u+j],mul(z,b[j]));trim(r);}a=b;b=r;
 }
 return a.length-1;
}
const prep=([a,b,c,d])=>[ppow([b,a],10).map(neg),ppow([d,c],15)];
const base=idx.map(i=>prep(un[i]));
function height([a,b],[c,d]){
 let x=padd(a,c),y=padd(b,d);if(x.length===0){if(y.length===0)return 10;let ey=padd(b,d.map(neg));if(!ey.length)return -10;}
 let m=Math.min(x.length?11-x.length:99,y.length?16-y.length:99);
 return 5-m-gcd(x,y);
}
function act(M,semi,sw=1){
 let hf=idx.map(i=>{let s=un[i].map(x=>semi?conj(x):x), v=Array.from({length:4},(_,j)=>add(mul(s[(j&2)],M[j&1]),mul(s[(j&2)+1],M[(j&1)+2])));let x=prep(v);if(sw!==1)x[0]=x[0].map(u=>mul(sw,u));return base.map(y=>height(x,y));});
 const z=pm(pm(pm(BInv,hf),tr(BInv)),gi).map(r=>r.map(x=>x>p/2?x-p:x));if(!eq(prod(prod(z,G),tr(z)),G))throw Error("bad isometry");
 const hz=prod(prod(B,z),prod(G,tr(B)));if(!eq(hz,hf))throw Error("bad height identity");return z;
}
let a=1;while(mul(a,conj(a))!==28)a++;
const N=[1,conj(a),a,28], M=N.map((x,i)=>add(mul(fp,x),i===0||i===3?1:0));
const S=act([0,1,28,0],true), A=act(M,false), F=act([28,0,0,1],false), W=act([0,1,1,0],false);
let om=2; while(add(add(mul(om,om),om),1)!==0)om++; const J=act([1,0,0,1],false,om); const tst=M=>M.reduce((s,r,i)=>s+r[i],0);
const Bnormal=act([248,777,93,248],false);const out={Bnormal,S,A,J,F,W,M,om,a,com:eq(prod(S,A),prod(A,S)),frobenius:[eq(prod(S,S),I),tst(S)],traceA:tst(A),same:eq(prod(A,J),prod(J,A)),pairs:[F,W].map(x=>[eq(prod(x,x),I),tst(x)])};
return out;
});




const mod=(x,p)=>((x%p)+p)%p;
const bit=r=>r.reduce((a,v,j)=>a | ((BigInt(v)&1n)<<BigInt(j)),0n);
function makeC(a,W){
 const {G,L}=a,n=G.length,S=1n<<40n;
 function bare(A,cb){
  let B=A.map(r=>r.map(BigInt)),d=1n;
  for(let j=0;j<A.length;j++){
   const q=B[j][j];
   if(q<=0n)throw Error("SPD");
   if(cb)cb(B,d,q,j);
   for(let i=j+1;i<A.length;i++)for(let k=j+1;k<=i;k++){
    const z=B[i][k]*q-B[i][j]*B[k][j];
    if(z%d)throw Error("bareiss");
    B[i][k]=z/d;
   }
   d=q;
  }return d;
 }
 const floor=(a,d)=>a>=0n?a/d:(a-d+1n)/d;
 const B=G.map(r=>r.map(_=>0)),D=[];
 const dt=bare(G,(X,d,q,k)=>{
  if(q*2n<d||q>16n*d)throw Error("LDL diagonal");
  D[k]=Number(floor(q*S,d))/Number(S);
  for(let j=k+1;j<n;j++){
   const u=X[j][k];
   if(u<-q||u>q)throw Error("LLL coefficient");
   B[k][j]=Number(floor(u*S,q))/Number(S);
  }
 });
 for(let j=0;j<n;j++){
  const Q=G.filter((_,k)=>j!==k).map(r=>r.filter((_,k)=>j!==k)),adj=bare(Q);
  if(24n*adj>1024n*dt)throw Error("coordinate cap32 at norm24");
 }
 const par=L.map(bit),forms=W.map(w=>L.map(r=>mod(r.reduce((s,v,j)=>s+v*w[j],0),29)));
 let E=[];
 for(let i=0;i<n;i++){
  let x=par[i],u=1<<i;for(const [p,a,b] of E)if(x&p){x^=a;u^=b;}
  if(!x)throw Error("half parity dependent");
  E.push([x&-x,x,u]);
 }
 function solve(x){let u=0;for(const [p,a,b] of E)if(x&p){x^=a;u^=b;}if(x)throw Error("different parity spaces");return u;}
 function parity(z){let y=0n;for(let j=0;j<n;j++)if(z[j]&1)y^=par[j];return y;}
 function f(z){return mod(z.reduce((p,u,i)=>p+u*forms[0][i],0),29);}
 function physical(z){return L[0].map((_,j)=>z.reduce((p,v,i)=>p+v*L[i][j],0));}
 function len(z){let q=0;for(let i=0;i<n;i++)if(z[i]){q+=z[i]*z[i]*G[i][i];for(let j=0;j<i;j++)if(z[j])q+=2*z[i]*z[j]*G[i][j];}return q;}
 // Root counter only, not a floating assertion. Coordinate/radius pruning is outward padded globally.
 const pads=2**-16;
 function walk(rad,mask,on,stats,cap=Number.MAX_SAFE_INTEGER){
  let Z=Array(n).fill(0),halt=false;
  const step=mask<0?1:2;
  function dfs(i,rem){
   stats.nodes++;
   if(stats.nodes>=cap){stats.cut=true;halt=true;return;}
   if(i<0){if(on(Z,len(Z)))halt=true;return;}
   const U=B[i];let c=0;for(let j=i+1;j<n;j++)c-=U[j]*Z[j];
   const w=Math.sqrt(rem/D[i]),p=mask<0?0:((mask>>i)&1),x=(c-p)/step;
   const lo=Math.max(Math.ceil((-32-p)/step),Math.ceil(x-w/step-1e-8)),hi=Math.min(Math.floor((32-p)/step),Math.floor(x+w/step+1e-8));
   if(lo>hi)return;
   for(let q=lo;q<=hi;q++){
    let z=step*q+p,h=z-c,r=rem-D[i]*h*h;
    if(r< -1e-9)continue;
    Z[i]=z;dfs(i-1,Math.max(0,r));
    if(halt)break;
   }
   Z[i]=0;
  }
  dfs(n-1,rad+pads);
  return halt;
 }
 return {n,solve,parity,f,physical,walk,par,len,dt:dt.toString(),D,B,forms};
}
function verify(hs,W,stage,cap=350000000){
 const h={P:makeC(hs.P,W),M:makeC(hs.M,W)};
 for(let Q of h.P.par)h.M.solve(Q);
 for(let Q of h.M.par)h.P.solve(Q);
 let stats={nodes:0,cut:false,total:0,rootTried:0,companionQueries:0,leaves:0,sections:{},n:stage},winner=null;
 const ant=z=>z.find(x=>x!==0)>0, ip=(a,b)=>mod(a.reduce((s,v,j)=>s+v*b[j],0),29);
 if(stage==="pure")for(const [p,a] of Object.entries(h)){
   let card=0,labels=Array(29).fill(0);
   a.walk(6,-1,(z,n)=>{if(n===6&&ant(z)){card++;let f=a.f(z);labels[f]++;if(!f){let v=a.physical(z);winner={p,n,z:z.slice(),v,lab:[ip(v,W[0]),ip(v,W[1])]};return true;}}return false;},stats,cap);
   stats.sections[p]={card,labels};if(winner||stats.cut)break;
 }
 else{
  const [P,min,max]=stage, a=h[P],b=h[P==="P"?"M":"P"];let c={};
  a.walk(max,-1,(z,q)=>{
   if(q<min||q>max||!ant(z))return false;
   (c[q]??={a:0,b:0}).a++;stats.rootTried++;
   // parity class in the opposite-coordinate basis, by full mod-two rank.
   const mask=b.solve(a.parity(z)), ell=a.f(z),remain=24-q;stats.companionQueries++;
   b.walk(remain,mask,(w,r)=>{
    if(r!==remain)return false;
    c[q].b++;stats.leaves++;
    if((ell+b.f(w))%29!==0)return false;
    const v1=a.physical(z),v2=b.physical(w),zz=v1.map((t,i)=>(t+v2[i])/2);
    if(!zz.every(Number.isInteger))throw Error("glue");
    winner={p:P,n:[q,r],z:z.slice(),w:w.slice(),v:zz,lab:[ip(zz,W[0]),ip(zz,W[1])]};return true;
   },stats,cap);
   return !!winner||stats.cut;
  },stats,cap);stats.sections=c;
 }
 return {stats,winner,det:[h.P.dt,h.M.dt]};
}

const [cert,unitary,artifact,outname]=process.argv.slice(2);
const lit=JSON.parse(fs.readFileSync(artifact,"utf8")), {P,M,Z}=lit;
const Npz=decodeNpz(pin(cert,"8b0e298df62a8476f22bd0e4fd4095085f4f4916").toString("base64"));
const Un=JSON.parse(pin(unitary,"fc40f0d04e37136bc0133820b1916da7a49f4d4d").toString("utf8")).unitaries;
const n=56,Mtx=a=>Array.from({length:a.shape[0]},(_,i)=>a.z.slice(i*n,i*n+n));
const G0=Mtx(Npz["G.npy"]),Y=Mtx(Npz["point_coordinates.npy"]);
const act=recoverIsometries({G:G0,Y},Un);
assert.deepEqual(act.M,[30,348,348,813]); assert.equal(act.om,159);
const big=a=>a.map(r=>r.map(BigInt)), str=a=>a.map(r=>r.map(String));
const nt=x=>{const a=Number(x);assert(Number.isSafeInteger(a));return a;};
const tr=a=>a[0].map((_,j)=>a.map(r=>r[j]));
const mul=(a,b)=>{const t=tr(b);return a.map(r=>t.map(q=>r.reduce((s,v,j)=>s+v*q[j],0n)));};
const eq=(a,b)=>a.length===b.length&&a.every((r,i)=>r.length===b[i].length&&r.every((v,j)=>v===b[i][j]));
const zip=(a,b,f)=>a.map((r,i)=>r.map((v,j)=>f(v,b[i][j])));
const II=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j))),Zero=II.map(r=>r.map(_=>0n));
const A=big(act.A),Q0=big(G0),delta=zip(A,II,(a,b)=>a-b),div=(a,d)=>a.map(r=>r.map(v=>{assert.equal(v%d,0n);return v/d;}));
let A0=II,Sum=II,N=Zero;
for(let j=1;j<29;j++){
 A0=mul(A0,A);Sum=zip(Sum,A0,(a,b)=>a+b);N=zip(N,A0,(a,b)=>a+BigInt(j)*b);
}
assert(eq(mul(A0,A),II));assert(eq(Sum,Zero));assert(eq(mul(N,delta),II.map(r=>r.map(v=>v*29n))));
const Q1=div(mul(mul(N,Q0),tr(N)),841n);
assert(Q1.every((r,i)=>r[i]%2n===0n));
const detSP=a=>{
 a=a.map(r=>[...r]);let d=1n;
 for(let k=0;k<a.length;k++){
  const q=a[k][k];assert(q>0n);
  for(let i=k+1;i<a.length;i++)for(let j=k+1;j<=i;j++){
   const w=q*a[i][j]-a[i][k]*a[j][k];assert.equal(w%d,0n);a[i][j]=w/d;
  }
  d=q;
 }
 return d;
};
assert.equal(detSP(Q0),29n**8n);assert.equal(detSP(Q1),29n**4n);
assert(Q0.some((r,i)=>r[i]===10n));
assert.equal(Z.length,2);assert.deepEqual(Z.map(r=>r.slice(-2)),[[1,0],[0,1]]);
assert(mul(delta,tr(big(Z))).every(r=>r.every(v=>v%29n===0n)));
const ap=big(P),am=big(M);
assert(ap.length===28&&am.length===28&&ap.every(r=>r.length===n)&&am.every(r=>r.length===n));
assert(mul(mul(ap,Q1),tr(am)).every(r=>r.every(v=>v===0n)));
const Gp=mul(mul(ap,Q1),tr(ap)),Gm=mul(mul(am,Q1),tr(am));
const diam=2n**28n*29n**2n;
assert.equal(detSP(Gp),diam);assert.equal(detSP(Gm),diam);
const hs={P:{G:Gp.map(r=>r.map(nt)),L:P},M:{G:Gm.map(r=>r.map(nt)),L:M}};
assert(Object.values(hs).every(v=>v.G.flat().every(x=>Math.abs(x)<=1000)));
const CS=Object.values(hs).map(v=>makeC(v,Z));
for(let i=0;i<2;i++)for(const x of CS[i].par)CS[1-i].solve(x);
const input=CS.flatMap((t,i)=>[...t.D.map(v=>Math.round(v*2**40)),...t.B.flat().map(v=>Math.round(v*2**40)),...Object.values(hs)[i].G.flat(),...t.par.map(v=>CS[1-i].solve(v)>>>0),...t.forms[0]]).join(" ")+"\n";
if(outname)fs.writeFileSync(outname,input);
console.log("COMPLETE EXACT INPUT",crypto.createHash("sha256").update(input).digest("hex"));
const phase=II[55], J=big(act.J),J2=mul(J,J),B0=big(act.Bnormal),B1=div(mul(mul(N,B0),delta),29n);
assert(eq(mul(mul(B1,Q1),tr(B1)),Q1));
assert(eq(mul(mul(J,Q1),tr(J)),Q1));
assert(eq(zip(zip(J2,J,(a,b)=>a+b),II,(a,b)=>a+b),Zero));
assert(eq(mul(J,delta),mul(delta,J)));
const Jp=J[55],J2p=J2[55], labels=x=>mul([x],tr(big(Z)))[0].map(y=>Number((y%29n+29n)%29n));
assert.deepEqual(labels(phase),[0,1]);assert.notEqual(labels(Jp)[0],0);
const diff=phase.map((v,j)=>v-Jp[j]);let b=phase,word=-1;
for(let j=0;j<28;j++){
 if(JSON.stringify(labels(mul([b],J2)[0]))===JSON.stringify(labels(diff)))word=j;
 b=mul([b],B1)[0];
}
assert(word>=0);
const ab=a=>a.every(v=>v===0);
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++){
 const q=2*(a*a+b*b-a*b);
 if(q>0&&q<10)assert(!ab(labels(phase.map((u,j)=>BigInt(a)*u+BigInt(b)*Jp[j]))));
}
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++){
 const q=a*a+b*b+c*c;
 if(q>0&&q<10&&(a+b+c)%2===0)assert(!ab(labels(phase.map((u,j)=>BigInt(a)*u+BigInt(b)*Jp[j]+BigInt(c)*J2p[j]))));
}
assert(32768n*3n**28n*32n**59n>144n*29n**8n*37n**59n);
console.log("TAILS PASS conditional on all 9 absence receipts", {oppositeRootWord:word,ratiosSquared57:"3/2",ratiosSquared58:"9/4",ratioSquared59Numerator:(32768n*3n**28n*32n**59n).toString(),ratioSquared59Denominator:(144n*29n**8n*37n**59n).toString()});
if(process.env.REPLAY_JS==="1"){
 const ops=["pure",["P",6,6],["M",6,6],["P",8,8],["M",8,8],["P",10,10],["M",10,10],["P",12,12]];
 for(const st of ops){const r=verify(hs,Z,st,Number.MAX_SAFE_INTEGER);console.log(JSON.stringify(r));assert(!r.winner&&!r.stats.cut);}
}

