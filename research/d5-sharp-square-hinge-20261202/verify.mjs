import assert from "node:assert/strict";
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a<0n?-a:a;};
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b>0n);const d=gcd(a,b);return [a/d,b/d];}
const D=s=>{s=String(s);if(s.includes("/"))return Q(...s.split("/"));const [a,b='']=s.replace(/^-/, '').split('.');return Q((s.startsWith('-')?'-':'')+(a||'0')+b,10n**BigInt(b.length));};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)), lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const sq=a=>pow(a,2), Q0=D(0), Q1=D(1);
let checks=0;const ck=(ok, msg)=>{assert(ok,msg??"exact check");checks++;};

const prod=xs=>xs.reduce(mul,Q1),sum=xs=>xs.reduce(add,Q0);
const eq=(a,b,tag)=>ck(!lt(a,b)&&!lt(b,a),tag);
const pos=(a,tag)=>ck(lt(Q0,a),tag);
const T=Q(17,10),r2=Q(169,100),edge=Q(6,5), gm=sub(Q(2),div(edge,Q(2)));
eq(sub(mul(Q(36),T),Q(60)),edge,"short six-site edge excess");
ck(lt(div(edge,mul(Q(8),gm)),Q(1,4)),"tetra circumcircle point lies inside its primal tetra");
pos(sub(sub(Q(4),Q(2)),Q(1,4)),"increasing b+2(2-b)^2/(4-b) for b>=1.5 (t<=.5)");
eq(add(Q(3,2),div(mul(Q(2),sq(Q(1,2))),Q(5,2))),T,"square gives sharp 90-degree threshold");
ck(lt(div(mul(Q(3),edge),mul(Q(16),gm)),Q(1,4)),"projected heights increase from A=0 lower envelope");
const hmin=sub(sub(Q(5,2),div(edge,Q(16))),div(sq(edge),mul(Q(64),gm)));
const ndot=sum([Q(1,2),div(edge,Q(8)),div(mul(Q(3),sq(edge)),mul(Q(64),gm))]);
ck(lt(ndot,mul(Q(3,10),hmin)),"sharp cutoff short turning > arccos(.3)");
ck(lt(sq(add(Q1,mul(Q(4),Q(3,10)))),Q(5)),"short turn exceeds 72 degrees");

const face=h=>sum([Q(2*h-2,h),div(edge,Q(h*h)),div(mul(sq(edge),sub(Q(2),Q(4,h))),mul(Q(4*h*h),gm))]);
const bHi=face(4),cHi=face(5);
ck(lt(bHi,Q(8,5))&&lt(cHi,Q(5,3)),"both genuine face feet lie in relative interior");
const xLo=div(sub(Q(8,5),bHi),sub(T,bHi)),xHi=div(sub(cHi,Q(3,2)),sub(T,Q(3,2)));
const a=D(".081"),b=D(".802"),c=D(".27");
ck(lt(a,xLo)&&lt(xHi,b),"entire transition interval");
for(const y of [a,b])ck(lt(sq(c),mul(y,sub(Q1,y))),"strict long half-area factor");
const eta=div(c,add(Q(2),c));
eq(eta,Q(27,227),"weighted long fraction");

const defs=Array.from({length:5},(_,i)=>sub(T,Q(2*i,i+1))),gap=sub(T,r2),dlast=defs.at(-1);
ck(lt(gap,dlast),"entire long comparator cone sits within barycentric simplex");
const mu=div(sum(defs.map((D,i)=>div(Q(5-i),D))),Q(15));
const lo=D(".005031"),sqtest=sub(div(gap,lo),Q1),disc=sub(Q1,mul(gap,mu));
pos(sqtest,"positive side of lower-root square");pos(disc,"positive discriminant");
ck(lt(disc,sq(sqtest)),"Jensen root > .005031");
const fL=div(pow(lo,5),prod(defs)),f=D(".000000000369");
ck(lt(f,fL),"certified long exterior credit");
const U=D(".504437299023206166"),old=D(".504437299023126"),newBound=D(".5044372990011");
const mixture=mul(eta,f),bound=mul(U,sub(Q1,mixture));
ck(lt(bound,newBound)&&lt(newBound,old),"strict actual arbitrary-packing endpoint");

function square(d){
 const b0=Q(2*d-4,d-1),t2=div(sq(sub(Q(2),b0)),sub(Q(4),b0));
 const qs=add(b0,mul(Q(2),t2)), qr=Q(2*d,d+1), ds=Q(4,d*(d-1)*(d+1));
 ck(lt(qs,Q(2*(d+1),d+2)),"saturation cannot cut d="+d);
 eq(sub(qs,qr),ds,"sharp high-dimensional excess d="+d);
 const def=Array.from({length:d},(_,i)=>sub(qr,Q(2*i,i+1)));
 eq(prod(def),pow(Q(2,d+1),d),"telescoping product d="+d);
 if(d>=28){
  const f=pow(Q(2,d*(d-1)),d), exp=d===28?72:146;
  ck(lt(f,Q(1n,10n**BigInt(exp))),"quantified high-D pure comparator obstruction");
 }
 return [qs,qr,ds].map(([a,b])=>String(a)+"/"+String(b));
}
const s5=square(5),s28=square(28),s48=square(48);
const format=([p,q],n=25)=>{const S=10n**BigInt(n),z=p*S/q;return String(z/S)+"."+String(z%S).padStart(n,"0");};
console.log(JSON.stringify({status:"exact pass",checks,B4:format(bHi),B5:format(cHi),
  longShare:"27/227",longExterior:format(fL),outside:format(mixture),computedEndpoint:format(bound),
  strict:".5044372990011",squareValues:{d5:s5,d28:s28,d48:s48}}));
