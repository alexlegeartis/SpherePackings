import assert from "node:assert/strict";
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a<0n?-a:a;};
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b>0n);const d=gcd(a,b);return [a/d,b/d];}
const D=s=>{s=String(s);if(s.includes("/"))return Q(...s.split("/"));const [a,b='']=s.replace(/^-/, '').split('.');return Q((s.startsWith('-')?'-':'')+(a||'0')+b,10n**BigInt(b.length));};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)), lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const sq=a=>pow(a,2), Q0=D(0), Q1=D(1);
let checks=0;const ck=(ok, msg)=>{assert(ok,msg??"exact check");checks++;};

const prod=a=>a.reduce(mul,Q1);
const params=[
 {d:6,R2:'167/100',delta:'.022287',imported:'.400340550250618',prior:'.400340550228628',cutoff:'.400340460063',lower:'.000000225277565'},
 {d:7,R2:'8/5',delta:'.076679',imported:'.318741391960',prior:'.318741391165762',cutoff:'.318663173710',lower:'.000245397217838'}
];
const format=([a,b],n=21)=>{const p=10n**BigInt(n),h=a*p/b;return (h/p).toString()+"."+(h%p).toString().padStart(n,'0');};
const raw=([a,b])=>a.toString()+"/"+b.toString();
const output=[];
for(const p of params){
 const Qd=Q(2*p.d,p.d+1), gap=D(p.delta), R2=D(p.R2);
 ck(lt(gap,Qd)&&lt(mul(Qd,R2),sq(sub(Qd,gap))),"positive flag projection threshold");
 const deficits=Array.from({length:p.d},(_,i)=>sub(Qd,Q(2*i,i+1)));
 const intercepts=deficits.map(a=>div(gap,a));
 const a=intercepts.at(-1);
 let outside=Q0;
 if(p.d===6) ck(lt(a,Q1),"whole d6 simplex retained");
 if(p.d===7){
  ck(lt(Q1,a)&&lt(intercepts.at(-2),Q1),"exactly one d7 vertex outside");
  outside=prod([Q0,...intercepts.slice(0,-1)].map(b=>div(sub(a,Q1),sub(a,b))));
  ck(lt(Q0,outside)&&lt(outside,Q1),"proper outside simplex");
 }
 const fraction=mul(div(pow(gap,p.d),prod(deficits)),sub(Q1,outside));
 ck(lt(D(p.lower),fraction),"outward exterior fraction");
 const ub=mul(D(p.imported),sub(Q1,fraction));
 ck(lt(ub,D(p.cutoff))&&lt(D(p.cutoff),D(p.prior)),"strict improvement");
 output.push({d:p.d,fraction:raw(fraction),fractionApprox:format(fraction),boundApprox:format(ub),strict:p.cutoff});
}
const Qi=Q(12,7), delta=D(".058128"), R2=D("8/5"), d7base=D(".318741391960");
ck(lt(delta,Qi)&&lt(mul(Qi,R2),sq(sub(Qi,delta))),"penultimate-flag ray clears crop");
const Def=Array.from({length:6},(_,j)=>sub(Qi,Q(2*j,j+1)));
const X=Def.map(a=>div(delta,a)), A=X.at(-1);
ck(lt(Q1,A)&&lt(X.at(-2),Q1),"precisely one outside vertex for first six coordinates");
const overlap=prod([Q0,...X.slice(0,-1)].map(b=>div(sub(A,Q1),sub(A,b))));
ck(lt(Q0,overlap)&&lt(overlap,Q1),"proper removed simplex");
const meanX=div(X.reduce(add,Q0),D(7));
const ext=mul(D(7),mul(prod(X),sub(sub(Q1,meanX),mul(overlap,div(sub(Q1,A),D(7))))));
ck(lt(D(".000335525"),ext),"penultimate flag exterior measure");
const bound=mul(d7base,sub(Q1,ext));
ck(lt(bound,D(".318634446"))&&lt(D(".318634446"),D(".318663173710")),"improved d7 endpoint");
console.log(JSON.stringify({d7Penultimate:{fraction:raw(ext),fractionApprox:format(ext),cutoffApprox:format(bound),ceiling:".318634446"},checks}));
