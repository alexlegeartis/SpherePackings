// Replay: node verify.mjs. Every inequality is exact BigInt arithmetic.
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
const x0='.001125',mu='.00461',A='.50462',alpha='.256';
lt(add(1,sq('.999')),sub(2,x0));
lt(1,mul('.501','1.999'));
lt(div(add(div('.03',8),mul('.751',x0)),sub(1,x0)),mu);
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
lt(mul(mul(4,'.501'),x0),sq('.0475'));
lt(mul(2,add(sq('.073'),sq('.166'))),sq(sub('.305','.0475')));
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
