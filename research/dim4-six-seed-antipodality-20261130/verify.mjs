import assert from 'node:assert/strict';

// Directed rational arithmetic: every strict decimal below is an exact fraction.
const q=x=>{
  let s=String(x), n=1n;
  if(s.startsWith('-')) { n=-1n;s=s.slice(1); }
  let [a,b='']=s.split('.'); return [n*BigInt((a||'0')+b),10n**BigInt(b.length)];
};
const add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]];
const neg=x=>[-x[0],x[1]];
const sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>[x[0]*y[0],x[1]*y[1]];
const div=(x,y)=>[x[0]*y[1],x[1]*y[0]];
const sq=x=>mul(x,x);
const sum=(...xs)=>xs.reduce(add,q(0));
const gt=(x,y)=>x[0]*y[1]>y[0]*x[1];
const lt=(x,y)=>gt(y,x);
const n=x=>Number(x[0])/Number(x[1]);
const between=(x,a,b)=>{assert(gt(x,a));assert(lt(x,b));};
function sqrtBounds(x, digits=12) {
  const m=10n**BigInt(digits), k=x[0]*m*m/x[1];
  let a=0n,b=1n;
  while(b*b<=k) b*=2n;
  while(b-a>1n){const c=(a+b)/2n;if(c*c<=k)a=c;else b=c;}
  assert(!gt(sq([a,m]),x)); assert(gt(sq([b,m]),x));
  return [[a,m],[b,m]];
}
const S=q('.03'), z=q('.0005'), A=q('.508'), b=q('.995'), s=q('.5075');
assert(!gt(sum(q('.5'),div(S,q(4)),z),A) && !lt(sum(q('.5'),div(S,q(4)),z),A));
assert(gt(sub(mul(q(2),sq(b)),q(1)),s));
assert(lt(mul(q(57),sq(A)),q(16)));
assert(lt(mul(sum(sq(q('.8')),q('.1875')),S),q('.05')));
assert(!lt(sub(q('.5'),sum(mul(q('.8'),S),mul(q(4),z))),q('.474')));

const c=[q(0),q('.86'),q('.695'),q('.475')], rho=q('.099');
for(let j=1;j<=3;j++) assert(lt(sq(c[j]),sub(q(1),mul(q(j),sq(A)))));
assert(lt(sq(rho),sub(q(1),sq(b))));
assert(lt(sub(q(1),sq(b)),sq(A)));
assert(gt(b,c[1]));
assert(lt(sub(q(1),sq(A)),sq(b)));
const corners=[];
for(let j=1;j<=3;j++) {
  for(let k=j;k<=3;k++) corners.push(sum(mul(c[j],c[k]),mul(q(Math.max(0,j+k-3)),sq(A))));
  corners.push(sum(mul(c[j],b),j===3?mul(A,rho):q(0)));
}
corners.push(sq(b));
assert(corners.length===10); assert(corners.every(v=>gt(v,s)));
const minimum=corners.reduce((x,y)=>lt(x,y)?x:y);
assert(!lt(minimum,q('.522917')) && !gt(minimum,q('.522917')));

assert(lt(div(s,b),q('.511')));
assert(gt(sub(q(1),sum(sq(q('.511')),mul(q(2),sq(A)))),sq(q('.47'))));
assert(lt(div(mul(q('.1'),q('.511')),q('1.995')),q('.026')));
assert(lt(div(q('1.05'),q('.444')),q('2.37')));
assert(lt(div(mul(q(4),z),q('.444')),q('.00451')));
assert(lt(sum(mul(q('2.37'),S),q('.00451')),q('.076')));
assert(lt(sq(q('1.415')),q('2.003')) && gt(sq(q('1.415')),q(2)));
assert(lt(sum(mul(q('2.37'),S),mul(q('1.415'),q('.00451'))),q('.0775')));
assert(lt(sq(q('.9971')),sub(q(1),sq(q('.076')))));
assert(lt(div(q('.076'),mul(q(2),q('1.9971'))),q('.0191')));
assert(gt(sq(q('.881')),sub(q(1),sq(q('.474')))));
assert(lt(div(q('.25'),q('.9971')),q('.252')));
assert(lt(div(add(q('.881'),q('.0191')),q('.9971')),q('.905')));
assert(lt(sum(q('.5'),mul(q('.252'),S),mul(q('.905'),q('.076'))),q('.577')));
assert(gt(sub(q(1),sum(sq(q('.577')),mul(q(2),sq(A)))),sq(q('.388'))));
assert(lt(sum(mul(q(3),sq(q('.112'))),sq(q('.077'))),q('.044')));
assert(lt(sum(mul(q('.905'),q('.076')),mul(q('1.002'),S),mul(q(3),z)),q('.101')));
assert(lt(div(q(2),sub(q(1),sum(mul(q(2),q('.101')),q('.044')))),q('2.66')));
assert(gt(sq(q('2.829')),q(8)));
assert(lt(mul(q('.252'),q('2.829')),q('1.002')));
assert(lt(sum(mul(mul(q('.905'),q('2.829')),q('.0775')),mul(q('1.002'),S),mul(q(12),z)),q('.235')));
assert(lt(div(q(2),q('1.9971')),q('1.002')));
const d2=sum(mul(q('2.66'),sq(q('.235'))),mul(q('1.002'),sq(q('.0775'))),mul(q(6),sq(z)));
assert(lt(d2,sq(q('.392')))); assert(lt(sq(q('.392')),sq(q('.4'))));
assert(lt(mul(q(2),sq(q('.021709'))),q('.000943')));
assert(lt(sum(q('.0001001'),q('.0001'),q('.00025')),z));
assert(gt(sub(div(q('.0002'),q('.0001001')),q(1)),q(0)));
assert(lt(sq(sub(div(q('.0002'),q('.0001001')),q(1))),q('.9998')));

// Exact displaced packing. Interval operations below only enclose positive square roots.
const e=div(q(1),q(75)), e2=sq(e);
const [cl,cu]=sqrtBounds(sum(q(1),mul(q(2),e),neg(e2)));
const [rl,ru]=sqrtBounds(sum(q(4),mul(q(4),e),mul(q(2),e2)));
const [tl,tu]=sqrtBounds(sum(q(4),mul(q(2),e2)));
assert(lt(ru,q('2.014')));
const budgetLow=sum(mul(q(12),sub(tl,q(2))),mul(q(6),sub(rl,q(2))));
const budgetHigh=sum(mul(q(12),sub(tu,q(2))),mul(q(6),sub(ru,q(2))));
assert(lt(budgetHigh,q('.082'))); assert(gt(budgetLow,q('.0813')));
const staticPair=div(mul(q(24),e2),add(q(2),e2));
const anti=(c,r)=>add(staticPair,mul(q(12),sub(q(1),div(sum(q(1),c,neg(e2)),r))));
const lo=anti(cu,rl), hi=anti(cl,ru);
between(lo,q('.00450158'),q('.00450160')); between(hi,q('.00450158'),q('.00450160'));
assert(gt(lo,div(q(9),q(2000))));
assert(lt(mul(q(2),e),q('.04'))); // each normalized displacement is bounded by 2e
assert(gt(sq(sub(q(1),q('.08'))),hi));
console.log(JSON.stringify({cornersMin:n(minimum),d2Upper:n(d2),budgetLower:n(budgetLow),budgetUpper:n(budgetHigh),oppositionLower:n(lo),oppositionUpper:n(hi),exactChecks:'pass'}));