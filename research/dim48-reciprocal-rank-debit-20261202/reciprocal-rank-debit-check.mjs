import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
const expected = "06bac6cd94c63fa30165a66281fac6a5691fdc185e161976176c4de8c1e28115";
const path = process.argv[2] ?? "verifications/general_angular_20261117/dim48/certificate.json";
const raw = readFileSync(path);
assert.equal(createHash("sha256").update(raw).digest("hex"), expected);
const cert = JSON.parse(raw);
assert.equal(cert.dimension,48);
assert.equal(cert.s_exact,"6");
function verify(cert,assert) {

const Q=10n**240n;
function floor(a,b){if(b<=0n)throw new Error('bad divisor');return a>=0n?a/b:-((-a+b-1n)/b);}
const ceil=(a,b)=>-floor(-a,b);
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const Pilo=314159265358979323846n, Pihi=314159265358979323847n, Pid=10n**20n;
function atanBounds(m,N){let b=BigInt(m),p=b,lo=0n,hi=0n;for(let j=0n;j<BigInt(N);j++){
 const q=p*(2n*j+1n),n=j%2n?-Q:Q;lo+=floor(n,q);hi+=ceil(n,q);p*=b*b;
}const w=ceil(Q,p*(2n*BigInt(N)+1n));if(N%2===0)hi+=w;else lo-=w;return [lo,hi];}
const [l5,u5]=atanBounds(5,36),[l239,u239]=atanBounds(239,36);
const pil=16n*l5-4n*u239, piu=16n*u5-4n*l239;
assert(pil*Pid>Pilo*Q&&piu*Pid<Pihi*Q);
const A_num=361n*Pihi,A_den=25n*Pid, AQ=A_num*(Q/A_den),t6=6n*Pihi*(Q/Pid);
assert(AQ*A_den===A_num*Q && AQ<46n*Q);
assert(6n*25n*25n*25n>361n*16n*16n); // sqrt(6)/(2R)>16/25.
assert(150n*5n<784n); // 6/(49*(16/25))<1/5.
const n=111;
assert(cert.fourier_polynomial.length===n+1);
const C=cert.fourier_polynomial.map((v,j)=>{let [a,b='1']=v.split('/');a=BigInt(a);b=BigInt(b);
  const z=a*Q*A_num**BigInt(j),d=b*A_den**BigInt(j);return [floor(z,d),ceil(z,d)];
});
const bin=Array.from({length:n+1},()=>Array(n+1).fill(0n));
for(let i=0;i<=n;i++){bin[i][0]=1n;for(let j=1;j<=i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];}
const beta=Array.from({length:n+1},(_,i)=>[0n,0n]);
for(let i=0;i<=n;i++)for(let j=0;j<=i;j++){
 beta[i][0]+=floor(C[j][0]*bin[i][j],bin[n][j]);beta[i][1]+=ceil(C[j][1]*bin[i][j],bin[n][j]);
}
function split(b){
 const L=[b[0]],R=[b.at(-1)];let B=b;
 while(B.length>1){B=B.slice(0,-1).map(([a,b],i)=>[floor(a+B[i+1][0],2n),ceil(b+B[i+1][1],2n)]);
 L.push(B[0]);R.push(B.at(-1));}
 return [L,R.reverse()];
}
function expU(x){
 let u=ceil(x,64n),t=Q,s=Q;assert(u<Q);
 for(let j=1n;j<=32n;j++){t=ceil(t*u,Q*j);s+=t;}
 s+=2n*ceil(t*u,Q*33n);
 for(let j=0;j<6;j++)s=ceil(s*s,Q);
 return s;
}
function capPower(l){let x=ceil((AQ-l)*Q,AQ),y=Q;
 for(let j=0;j<24;j++)y=ceil(y*x,Q);
 return y;}
let stack=[[0n,0,beta]],nbox=0,nleaf=0,D=0,minRatio=null;
while(stack.length){
 const [i,d,b]=stack.pop();nbox++;
 const pow=2n**BigInt(d),L=floor(AQ*i,pow),U=ceil(AQ*(i+1n),pow),
       m=b.reduce((p,x)=>min(p,x[0]),b[0][0]),cp=capPower(L),ex=expU(U),
       den=1000000000n*(L>=t6?5n:1n);
 if(m*den*Q>cp*ex){nleaf++;D=Math.max(D,d);continue;}
 if(d>=42)throw new Error("insufficient ["+i+","+d+"]");
 const [b1,b2]=split(b);stack.push([2n*i+1n,d+1,b2],[2n*i,d+1,b1]);
}
assert(nbox===2*nleaf-1);


let Qp=cert.fourier_polynomial.map(v=>{let [a,b='1']=v.split('/');return [floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];});
function taylor(Hlo,Hhi){
 const m=floor(Hlo+Hhi,2n),r=max(m-Hlo,Hhi-m);
 let L=[0n],U=[0n];
 for(let j=Qp.length-1;j>=0;j--){
   let LL=Array(L.length+1).fill(0n),UU=Array(U.length+1).fill(0n);
   for(let i=0;i<L.length;i++){
    LL[i]+=floor(L[i]*m,Q); UU[i]+=ceil(U[i]*m,Q);
    LL[i+1]+=floor(L[i]*r,Q);UU[i+1]+=ceil(U[i]*r,Q);
   }
   LL[0]+=Qp[j][0];UU[0]+=Qp[j][1];L=LL;U=UU;
 }
 let l=L[0];for(let j=1;j<L.length;j++)l-=max(-L[j],U[j]);return l;
}
let stack2=[[0n,0]],ct2=0,leaf2=0,D2=0;
while(stack2.length){
 let [i,d]=stack2.pop();let pow=2n**BigInt(d),L=floor(AQ*i,pow),U=ceil(AQ*(i+1n),pow);
 ct2++;
 const l=taylor(L,U), cp=capPower(L),ex=expU(U),den=1000000000n*(L>=t6?5n:1n);
 if(l*den*Q>cp*ex){leaf2++;D2=max(D2,d);continue;}
 assert(d<42);
 stack2.push([2n*i+1n,d+1],[2n*i,d+1]);
}
assert(ct2===2*leaf2-1);
const factorial=n=>{let z=1n;for(let j=1n;j<=BigInt(n);j++)z*=j;return z;};
const fac24=factorial(24),fac48=factorial(48);
assert(4n**24n*fac24**2n*Pid<3n*Pilo*fac48); // V47/V48<3.
function gg(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a;}
const rat=(a,b=1n)=>{let g=gg(a,b);return[a/g,b/g];};
const R=(s)=>{let [a,b='1']=String(s).split('/');return rat(BigInt(a),BigInt(b));};
const plus=([a,b],[c,d])=>rat(a*d+b*c,b*d), times=([a,b],[c,d])=>rat(a*c,b*d),
 minus=(x,[a,b])=>plus(x,[-a,b]),
 lt=([a,b],[c,d])=>a*d<c*b, divide=([a,b],[c,d])=>rat(a*d,b*c);
const one=rat(1n),zero=rat(0n),c=rat(1n,1000000000n),P0=R(cert.physical_polynomial[0]),H0=R(cert.fourier_polynomial[0]),
 C0=R(cert.C_exact),Csum=plus(P0,C0),Ugas=divide(Csum,H0);
assert(lt(c,H0)&&Ugas[0]*R(cert.objective_exact)[1]===R(cert.objective_exact)[0]*Ugas[1]);
const VL=rat((Pilo*361n)**24n,(Pid*100n)**24n*fac24); // V48(19/10) lower.
const pscale=rat((Pihi*3n)**24n,(Pid*2n)**24n*fac24); // normalized min sqrt(6), ball radius sqrt(6)/2.
assert(lt(Ugas,VL)&&lt(rat(33n),VL));
const Unew=divide(minus(Csum,times(c,VL)),minus(H0,c));
assert(lt(zero,Unew)&&lt(Unew,Ugas));
const Dout=times(Unew,pscale),strict=rat(40691468564n,10n**17n);
assert(lt(Dout,strict));
const prev=rat(40691468600n,10n**17n);
assert(lt(strict,prev));
const rel=divide(minus(Ugas,Unew),Ugas);
assert(lt(rat(88n,10n**11n),rel)&&lt(rel,rat(89n,10n**11n)));
return {nbox,nleaf,D,ct2,leaf2,D2,strict:"<4.0691468564e-7",relativeGuaranteed:"between 8.8e-10 and 8.9e-10"};

}
console.log("PASS",verify(cert,assert));
