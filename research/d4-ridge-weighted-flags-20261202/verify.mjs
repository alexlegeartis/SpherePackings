import assert from "node:assert/strict";
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a<0n?-a:a;};
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b>0n);const d=gcd(a,b);return [a/d,b/d];}
const D=s=>{s=String(s);if(s.includes("/"))return Q(...s.split("/"));const [a,b='']=s.replace(/^-/, '').split('.');return Q((s.startsWith('-')?'-':'')+(a||'0')+b,10n**BigInt(b.length));};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)), lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const sq=a=>pow(a,2), Q0=D(0), Q1=D(1);
let checks=0;const ck=(ok, msg)=>{assert(ok,msg??"exact check");checks++;};

const den=Q(817,500), e=Q(17,20), half=D(".5"), r2=Q(3,2);
const m=x=>mul(x,e);
const prod=xs=>xs.reduce(mul,Q1), sum=xs=>xs.reduce(add,Q0);
const pos=(x,tag)=>ck(lt(Q0,x),tag);
const equal=(a,b,tag)=>ck(!lt(a,b)&&!lt(b,a),tag);
equal(sub(mul(Q(25),den),Q(40)),e,"short simplex total excess");
const gm=sub(Q(2),div(e,Q(2)));
ck(lt(e,gm),"projected-height derivative strong");
pos(sub(Q(2,3),div(e,Q(2))),"short hinge dot baseline");
pos(sub(Q(7,18),div(e,mul(Q(24),gm))),"short hinge dot coefficient");
ck(lt(add(Q(1,9),div(e,mul(Q(54),gm))),Q(1,8)),"height error bound");
const dotB=sum([Q(2,3),div(e,Q(6)),div(sq(e),Q(48))]), limit=D(".309");
ck(lt(Q(1,4),sub(Q(5,18),div(sq(e),mul(Q(48),sub(Q(4),e))))),"dot slope");
ck(lt(dotB,mul(limit,Q(8,3)))&&lt(mul(limit,Q(1,8)),Q(1,4)),"upper short hinge cosine");
ck(lt(sq(add(Q1,mul(Q(4),limit))),Q(5)),"positive separation from cos72");

function subface(h){
 const a=Q(2*(h-1),h), h2=Q(h*h);
 return sum([a,div(e,h2),div(mul(sq(e),sub(Q(2),Q(4,h))),prod([Q(4),h2,gm]))]);
}
const bHi=subface(3),cHi=subface(4);
ck(lt(bHi,Q(3,2))&&lt(cHi,Q(8,5)),"subface circumcentres strictly inside the real Voronoi faces");
ck(lt(cHi,den),"short endpoint projection ordering");
const xLo=div(sub(Q(3,2),bHi),sub(den,bHi)), xHi=div(sub(cHi,Q(4,3)),sub(den,Q(4,3)));
const a=D(".32"), b=D(".755"), d=D(".43");
ck(lt(a,xLo)&&lt(xHi,b),"whole transition product lies in (.32,.755)");
for(const t of [a,b])ck(lt(sq(d),mul(t,sub(Q1,t))),"concave x(1-x) endpoints");
const eta=div(d,add(Q(2),d));
equal(eta,Q(43,243),"long flag volume proportion from 2 transitions and <=8 short halves");

const defs=[den,sub(den,Q1),sub(den,Q(4,3)),sub(den,r2)], gap=defs.at(-1);
const mean=div(sum(defs.map((x,i)=>div(Q(4-i),x))),Q(10));
const rlo=D(".072614"), y=sub(div(gap,rlo),Q1);
pos(y,"directed lower root has positive rational comparison");
pos(sub(Q1,mul(gap,mean)),"mean root discriminant positive");
ck(lt(sub(Q1,mul(gap,mean)),sq(y)),"Jensen radius strictly exceeds lower root");
const fLower=div(pow(rlo,4),prod(defs)), f=D(".0006661");
ck(lt(f,fLower),"long flag exterior fraction over .0006661");
const p=D("833840337387141/2500000000000000000"), u=D("314035572616067/500000000000000");
ck(lt(p,f),"replacement beats baseline on every long flag");
const mix=add(p,mul(eta,sub(f,p))), ub=mul(u,sub(Q1,mix));
const relaxed=D(".627824700"), liStrong=D(".627861314291"), li=D(".627861660809877");
ck(lt(ub,relaxed)&&lt(relaxed,liStrong)&&lt(liStrong,li),"strict unrestricted endpoint, including stronger conditional Li comparator");

const Q0rad=Q(8,5), baseDefs=[Q0rad,sub(Q0rad,Q1),sub(Q0rad,Q(4,3)),sub(Q0rad,r2)];
const baseGap=baseDefs.at(-1), baseMean=div(sum(baseDefs.map((x,i)=>div(Q(4-i),x))),Q(10));
const baseSmall=D(".0535898"), rootCmp=sub(div(baseGap,baseSmall),Q1);
pos(rootCmp,"standalone ordinary Jensen lower root sign");
ck(lt(sub(Q1,mul(baseGap,baseMean)),sq(rootCmp)),"ordinary Jensen root lower");
const plain=D(".0003221");
ck(lt(plain,div(pow(baseSmall,4),prod(baseDefs))),"standalone ordinary Jensen fraction");
const plainMix=add(plain,mul(eta,sub(f,plain)));
const plainUb=mul(u,sub(Q1,plainMix));
ck(lt(plainUb,D(".627830612"))&&lt(D(".627830612"),liStrong),"strict standalone exterior fallback");

const format=([n,d],k=22)=>{const scale=10n**BigInt(k),p=n*scale/d;return String(p/scale)+"."+String(p%scale).padStart(k,"0");};
console.log(JSON.stringify({status:"exact pass",checks,q2SqUpper:format(bHi),q3SqUpper:format(cHi),xLo:format(xLo),xHi:format(xHi),
  longShare:"43/243",longExterior:format(fLower),mixedExterior:format(mix),derivedUpper:format(ub),strictBound:".627824700",standaloneExteriorCutoff:".627830612",standaloneExteriorComputed:format(plainUb)}));
