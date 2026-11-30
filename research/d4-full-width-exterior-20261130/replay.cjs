// All arithmetic checks below are exact BigInt rationals.
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(x,y)=>{
 if(y!==undefined){let a=BigInt(x),b=BigInt(y);if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
 const s=String(x),p=s.split('.');return p.length===1?F(BigInt(s),1n):F(BigInt(p.join('')),10n**BigInt(p[1].length));
};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d);
const sub=([a,b],[c,d])=>F(a*d-b*c,b*d);
const mul=([a,b],[c,d])=>F(a*c,b*d);
const div=([a,b],[c,d])=>F(a*d,b*c);
const pow=([a,b],n)=>F(a**BigInt(n),b**BigInt(n));
const lt=(a,b)=>sub(a,b)[0]<0n;
const check=(a,b,tag)=>{if(!lt(a,b))throw Error(tag)};
const pr=([a,b])=>Number(a)/Number(b);
const sum=(...args)=>args.reduce(add,F(0));
const R0=F('1.224744'),R1=F('1.224745'),H=F('1.308'),
      q0=F('1.264911'),q0u=F('1.264912'),q1=F('1.27828'),
      pi0=F('3.14159'),pi1=F(355,113),
      S0=F('.77459'),S1=F('.796'),SH=F('.843');
check(pow(R0,2),F(3,2),'R lower');check(F(3,2),pow(R1,2),'R upper');
check(pow(q0,2),F(8,5),'q0 lower');check(F(8,5),pow(q0u,2),'q0 upper');
check(pow(q1,2),F(817,500),'hinge threshold');
const d0=F(3,5),d1=sub(pow(q1,2),F(1)),dH=sub(pow(H,2),F(1));
check(pow(S0,2),d0,'sqrt .6 lower');
check(pow(S1,2),d1,'sqrt hinge lower');
check(pow(SH,2),dH,'sqrt H lower');
check(d0,pow(F('.775'),2),'sqrt .6 upper');
check(d1,F('.634'),'q1 denom first');check(d1,pow(F('.797'),2),'q1 denom second');
check(dH,pow(F('.844'),2),'sqrt H upper');
const cosU=x=>sum(F(1),div(pow(x,2),F(-2)),div(pow(x,4),F(24)),div(pow(x,6),F(-720)),div(pow(x,8),F(40320)));
const sinL=x=>sum(x,div(pow(x,3),F(-6)),div(pow(x,5),F(120)),div(pow(x,7),F(-5040)),div(pow(x,9),F(362880)),div(pow(x,11),F(-39916800)));
const ang=(q,s,beta0,x0)=>{
  const a=F(beta0),x=F(x0);
  check(cosU(a),div(F(1),q),'acos upper');
  check(div(sub(q,R0),mul(R0,s)),x,'atan upper');
  return add(a,mul(F(2),x));
};
const B0=ang(q0u,S0,'.6591','.0424'),B1=ang(q1,S1,'.6725','.055'),BH=ang(H,SH,'.701','.081');
const capB=b=>div(sub(b,div(sinL(mul(F(2),b)),F(2))),pi0);
const p0=F('.079'),p1=F('.091');
check(capB(B0),p0,'small cap');check(capB(B1),p1,'hinge cap');check(BH,F('.9'),'all beta');
const sin9U=sum(F('.9'),div(pow(F('.9'),3),F(-6)),div(pow(F('.9'),5),F(120)));
check(sin9U,F('.8'),'sin beta');
const Bprime=add(div(F(1),mul(q0,S0)),div(mul(F(2),sub(mul(R1,H),F(1))),mul(mul(R0,d0),S0)));
check(Bprime,F('3.2'),'beta derivative');
const Pprime=mul(mul(F(2,3),F('.64')),F('3.2')), L=F(1,4000);
const bracket=sub(add(F(8,5),mul(F(3),mul(q0,R0))),F(4));
const Vprime=div(mul(mul(div(pi0,F(3)),pow(sub(q0,R1),3)),bracket),mul(pow(dH,2),F('.844')));
check(mul(L,Pprime),Vprime,'compare derivatives');

const tightR=F('1.224744871391590'),tightQ=F('1.264911064067351');
const s0u=F('.774596669241484'),s1u=F('.796241017782934'),sHu=F('.8432');
check(F(3,2),pow(tightR,2),'tight crop upper');
check(pow(tightQ,2),F(8,5),'tight q0 lower');
check(d0,pow(s0u,2),'tight q0 denom upper');
check(d1,pow(s1u,2),'tight q1 denom upper');
check(dH,pow(sHu,2),'tight H denom upper');
check(F(1),mul(q0,F('.8')),'tangent plane is below .8');
check(mul(pow(F('1.21'),2),add(F(1),pow(F('.081'),2))),pow(R0,2),'wedge point stays above 1.21');
function fullCone(q,q2minus1,sUpper){
 const dif=sub(q,tightR), tanL=div(dif,mul(tightR,sUpper));
 const above=div(mul(div(pi0,F(3)),pow(dif,4)),mul(q2minus1,sUpper));
 const below=div(mul(F(9,10),mul(pi0,pow(tanL,5))),pow(add(F(1),pow(tanL,2)),2));
 // 9/10 = R^4 * (2/5), R^2=3/2.
 return [above,below,add(above,below)];
}
const [a0,j0,both0]=fullCone(tightQ,d0,s0u),[a1,j1,both1]=fullCone(q1,d1,s1u),[ah,jh,bothH]=fullCone(H,dH,sHu);
const v0=F('.00000624797'),v1=F('.00001844050'),vH=bothH;
check(v0,both0,'tight combined ordinary volume');
check(v1,both1,'tight combined hinge volume');
const ext=F('.000093415');
check(ext,add(vH,v0),'far cone plus opposite cone');
check(ext,add(v1,mul(F(12),v0)),'near with at least thirteen');
for(let k=0;k<=11;k++){
  const bases=add(v1,mul(F(k),v0)), cover=add(p1,mul(F(k),p0));
  check(cover,F(1),'small net cover deficit');
  check(ext,add(bases,mul(L,sub(F(1),cover))),'small net forces larger cones');
}
const U=F('.628071145232134'),gain=F('.00000259'),unit=div(pow(pi1,2),F(2));
const ceiling=F('.628063471');
const updated=div(U,add(F(1),div(mul(U,add(gain,ext)),unit)));
check(updated,ceiling,'density');
return {v0:pr(v0),v1:pr(v1),lowerWedge0:pr(j0),lowerWedge1:pr(j1),lowerWedgeH:pr(jh),cap0:pr(capB(B0)),cap1:pr(capB(B1)),VprimeLower:pr(Vprime),LPprimeUpper:pr(mul(L,Pprime)),near13:pr(add(v1,mul(F(12),v0))),far:pr(add(vH,v0)),outside:pr(ext),newDensity:pr(updated),strictCeiling:pr(ceiling)};
})());
