// Replay: node this-file.mjs. Every inequality is exact BigInt arithmetic.
import assert from 'node:assert/strict';
let checks=0;
function rat(x) {
 if(Array.isArray(x)) return x;
 const s=String(x),sg=s.startsWith('-')?-1n:1n;
 const [a,b='']=s.replace(/^-/,'').split('.');
 return [sg*BigInt((a||'0')+b),10n**BigInt(b.length)];
}
const add=(x,y)=>{x=rat(x);y=rat(y);return [x[0]*y[1]+y[0]*x[1],x[1]*y[1]]};
const neg=x=>{x=rat(x);return [-x[0],x[1]]};
const sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{x=rat(x);y=rat(y);return [x[0]*y[0],x[1]*y[1]]};
const div=(x,y)=>{x=rat(x);y=rat(y);assert(y[0]>0n);return [x[0]*y[1],x[1]*y[0]]};
const sq=x=>mul(x,x);
const lt=(x,y)=>{x=rat(x);y=rat(y);assert(x[0]*y[1]<y[0]*x[1]);++checks};
const pminus=t=>mul(sq(t),sub('.25',sq(t)));
const x0=div(1,165),mu='.00461',A='.50462',alpha='.256';
lt(sq('.9969'),sub(1,x0));
lt(1,mul('.501','1.9969'));
lt(mul(add('.751',mu),div(5,33)),'.115');
lt(add('.5',mu),A);
lt(mul(sq(A),add(A,'.5')),alpha);
const B0=mul(mul(alpha,11),mu),B=mul(mul(alpha,8),mu),l0='.274',h0='.418',l='.217',h='.45';
for(const [L,H,BX] of [[l0,h0,B0],[l,h,B]]){lt(BX,pminus(L));lt(BX,pminus(H))}
const capSq=mul(mul(add(A,'.5'),7),mu),cL0=sub('.25',sq(l0)),cH0=sq(h0);
lt(add(add(add('1.75',capSq),div(B0,cL0)),mul('.75',cL0)),2);
lt(2,sub(sub('2.25',div(B0,cH0)),mul('.75',cH0)));
lt(mul(4,B0),'.09');
const C='9.86',q=mul(mul(2,sub(A,'.5')),mul(8,mu));
lt(div(2,sub('.25',sq(l))),C);
lt(div(sub('.5',h),mul(sq(h),add('.5',h))),'.26');
const rhoSq='.1315';
lt(mul(add(C,4),add(B,div(q,C))),rhoSq);
lt(rhoSq,sq('.363'));
lt(mul(rhoSq,sq('3.363')),'1.5');
lt(mul(C,B),sq('.306'));
lt(mul('.75',sq('.306')),sq('.266'));
lt(sq('.85'),'.734');
lt(div('.266','.734'),'.363');
lt(div(mul(2,sub(A,h)),'.85'),'.13');
lt(A,sub(1,div(sq('.13'),2)));
lt(mul(mul('.363',2),A),h);
const e=mul(add(add(1,mul(2,'.363')),mul('1.363',sub(A,'.5'))),mul(8,mu));
lt(e,'.064');
lt(2,sq('1.415'));
lt(6,sq('2.45'));
lt(mul(2,mul('1.225','.306')),1);
lt(mul('1.415','.064'),div(sub('.14',mul('1.225',sq('.14'))),'1.266'));
lt(mul('.75',sq('.14')),sq('.122'));
lt(sq('.937'),'.878');
lt(div('.14','1.937'),'.073');
lt(div('.14',mul('.937','1.937')),'.078');
lt(1,mul('.937','1.068'));
lt(add(mul('.26',B),mul(sub(A,'.5'),mul(8,mu))),sq('.052'));
lt(add(mul('1.415','.078'),mul('1.068','.052')),'.166');
lt(mul(mul(4,'.501'),x0),sq('.111'));
lt(mul(2,add(sq('.073'),sq('.166'))),sq('.257'));
lt(add('.257','.111'),'.37');
lt('.37','.4');
function pop(n){let m=0;for(;n;n&=n-1)++m;return m}
function connectedCubic(N){
 const e=Array(N).fill(0),degree=e.slice();let count=0,min=Infinity;
 function visit(i,V){
  if(i===N){if(V!==N)return;++count;let odd=0;
   for(let a=0;a<N;++a)for(let b=a+1;b<N;++b)if(pop(e[a]&e[b])&1)++odd;
   min=Math.min(min,odd);return;
  }
  if(i>=V)return;
  const d=3-degree[i];if(d===0){visit(i+1,V);return}
  const possible=[],selected=[];
  for(let j=i+1;j<V;++j)if(degree[j]<3&&((e[i]>>>j)&1)===0)possible.push(j);
  function choose(k,remaining){
   if(k===possible.length||remaining===0){
    if(V+remaining>N)return;
    for(let t=0;t<remaining;++t)selected.push(V+t);
    for(const j of selected){e[i]^=1<<j;e[j]^=1<<i;++degree[i];++degree[j]}
    visit(i+1,V+remaining);
    for(const j of selected){e[i]^=1<<j;e[j]^=1<<i;--degree[i];--degree[j]}
    for(let t=0;t<remaining;++t)selected.pop();
    return;
   }
   choose(k+1,remaining);
   selected.push(possible[k]);choose(k+1,remaining-1);selected.pop();
  }
  choose(0,d);
 }
 visit(0,1);return [count,min];
}
const r6=connectedCubic(6),r12=connectedCubic(12);
assert.deepEqual(r6,[5,6]);assert.deepEqual(r12,[9609,12]);
console.log(JSON.stringify({rationalChecks:checks,connected6:r6,connected12:r12}));

// New signed-moment extraction, before the frozen projective-axis table.
const pprime=r=>sub(mul(4,mul(sq(r),r)),div(r,2));
lt('.5075',sub(mul(2,sq('.9')),1));  // two deep candidates cannot share a vertex
lt(add(mul(11,'.75'),'.04'),9);
lt(div('.04',pprime('.9')),'.017');
lt('3.3',pprime('.983'));
lt(div('.04','6.6'),'.006061'); // useful diagnostic only
lt('.03',mul(8,sub('.00461',mul('.115','.00747'))));
lt('.02',mul(8,sub('.00461',mul('.115','.01834'))));
lt('.01',mul(8,sub('.00461',mul('.115','.02921'))));
function calcSignedAsymmetry() {
 // Exact fixed point with outward rounding for the 12/6/6 translated shell.
 const S=10n**32n;
 const ip=(x,y=x)=>[x,y];
 const floor=(x,y)=>{let a=x/y;if(x%y<0n)a--;return a};
 const ceil=(x,y)=>-floor(-x,y);
 const ir=(x,y=1n)=>ip(floor(S*x,y),ceil(S*x,y));
 const iadd=(x,y)=>ip(x[0]+y[0],x[1]+y[1]);
 const ineg=x=>ip(-x[1],-x[0]), isub=(x,y)=>iadd(x,ineg(y));
 function imul(x,y) {const a=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return ip(floor(a[0],S),ceil(a[3],S));}
 const idiv=(x,y)=>{assert(y[0]>0n);return imul(x,ip(floor(S*S,y[1]),ceil(S*S,y[0])));};
 const i0=ir(0n), i1=ir(1n), e=ir(1n,205n), e2=imul(e,e);
 const isqrt=n=>{let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){const m=(a+b)>>1n;if(m*m<=n)a=m;else b=m;}return a;};
 const rt=x=>{assert(x[0]>=0n);const a=isqrt(x[0]*S),b=isqrt(x[1]*S);return ip(a,b+1n);};
 const mulN=(a,n)=>n<0n?imul(a,ir(n)):ip(a[0]*n,a[1]*n);
 const I=[...Array(3).keys()];
 const c=rt(iadd(i1,isub(mulN(e,2n),e2)));
 const q0=iadd(ir(2n),e2), q1=iadd(q0,mulN(e,2n)), q2=ir(2n);
 const Z=[];
 for(let i of I)for(let j of I)if(j>i)
   for(const a of [-1n,1n])for(const b of [-1n,1n]){
    const v=[i0,i0,i0,e];v[i]=ir(a);v[j]=ir(b);Z.push([v,q0]);
   }
 for(let i of I)for(const a of [-1n,1n]){
    const u=[i0,i0,i0,iadd(i1,e)], v=[i0,i0,i0,isub(e,i1)];
    u[i]=ir(a);v[i]=mulN(c,a);
    Z.push([u,q1],[v,q2]);
 }
 let B=i0, P=i0, deep=0;
 for(let i=0;i<Z.length;i++)for(let j=i+1;j<Z.length;j++){
  const dot=Z[i][0].reduce((s,x,k)=>iadd(s,imul(x,Z[j][0][k])),i0);
  const quo=idiv(imul(dot,dot),imul(Z[i][1],Z[j][1]));
  if(dot[1]<0n&&quo[0]>ir(81n,100n)[1]){++deep;continue;}
  assert(dot[0]>=0n||quo[1]<ir(81n,100n)[0]);
  const pval=imul(quo,isub(quo,ir(1n,4n)));
  B=iadd(B,pval);
  P=iadd(P,ip(pval[0]>0n?pval[0]:0n,pval[1]>0n?pval[1]:0n));
 }
 const sig=iadd(mulN(isub(rt(mulN(q0,2n)),ir(2n)),12n),mulN(isub(rt(mulN(q1,2n)),ir(2n)),6n));
 assert(deep===12&&Z.length===24);
 assert(sig[0]>ir(2944n,100000n)[1]&&sig[1]<ir(2945n,100000n)[0]);
 assert(B[0]>ir(1163n,1000000n)[1]&&B[1]<ir(1165n,1000000n)[0]);
 assert(P[0]>ir(4463n,100000n)[1]&&P[1]<ir(4464n,100000n)[0]);
 assert(iadd(imul(sig,ir(1n,8n)),imul(B,ir(23n,200n)))[1]<ir(461n,100000n)[0]);
 return {sigLo:Number(sig[0])/Number(S),sigHi:Number(sig[1])/Number(S),signed:Number(B[0])/Number(S),positiveOnly:Number(P[0])/Number(S)};
}
console.log(JSON.stringify({asymmetricShell:calcSignedAsymmetry()}));
