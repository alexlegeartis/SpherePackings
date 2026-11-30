/* Exact hosted/Node replay. Invoke with the pinned certificates.json as argv[2].
The no-source moment gates do not rely on this input; only the specific joint cubic test does. */

const G=(a,b)=>b?G(b,a%b):(a<0n?-a:a), abs=a=>a<0n?-a:a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=G(a,b);return [a/g,b/g]};
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), sub=(x,y)=>add(x,[-y[0],y[1]]), mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]), div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]), sq=x=>mul(x,x);
const sign=x=>x[0]<0n?-1:x[0]>0n?1:0, cmp=(x,y)=>sign(sub(x,y));
const str=x=>x.join("/");
function spectral(A,B,name,nmax=45){
const norm=[],mon=[],K=[],diag=[],forward=[],chi=[],dets=[];
let vprev=Q(0),v=Q(1),N=1n,ks=Q(0), pivot=Q(0),row=Q(0), cs=Q(0),ds=1;
for(let k=0;k<nmax;k++){
 const r=4n*BigInt(k)*BigInt(21+k),d=Q(44+4*k);
 const next=sub(mul(sub(A,d),v),mul(Q(r),vprev));
 if(k)N*=r;
 norm.push(N);mon.push(v);
 ks=add(ks,div(sq(v),Q(N)));
 K.push(ks);
 let m=mul(Q(N),sub(d,B)),b=v;
 if(k){m=sub(m,div(Q(N*N),pivot));b=sub(b,div(mul(Q(N),row),pivot));}
 if(!sign(m))throw Error("zero original pivot");
 pivot=m;row=b;
 diag.push(m);forward.push(b);
 cs=add(cs,div(sq(b),m));chi.push(cs);
 ds*=sign(m);dets.push(ds);
 [vprev,v]=[v,next];
}
 let first=null,drows=[];
for(let d=1;d<2*nmax;d++){
 let k0=Math.floor(d/2),k1=Math.floor((d-1)/2),alpha=div(sub(B,A),K[k0]);
 let leading=Array.from({length:k1+1},(_,j)=>dets[j]*sign(add(Q(1),mul(alpha,chi[j]))));
 if(leading.includes(0))throw Error("zero compressed pivot");
 if(leading.some(a=>a<0)){first={d,negativeLeading:leading.map((a,i)=>a<0?i+1:0).filter(Boolean),priorPositive:drows.at(-1)};break;}
 drows.push({d,count:leading.length});
}
 return {name,first,norm,mon,K,diag,forward,chi,dets};
}

function oldQ(row,w){
const Ls=[], d=Q(0); let l=Q(1), p=Q(0);
for(let k=0;k<row.d.length;k++){
 Ls.push(l); let n=div(sub(mul(sub(Q(2*k+22),w),l),mul(Q(k+21),p)),Q(k+1));[p,l]=[l,n];
}
let sum=Q(0);
for(let k=0;k<row.d.length;k++){
let ck=Q(0);for(let j=0;j<=k;j++)ck=add(ck,mul(Q((-1)**j*(j+1)),Ls[k-j]));
sum=add(sum,div(mul(mul(Q((-1)**k),parse(row.d[k])),ck),Q(bn(k+23,23))));
}
return sum;
}

function oldQAbsBound(row,w){
 let Ls=[],l=Q(1),p=Q(0);
 for(let k=0;k<row.d.length;k++) {Ls.push(l); let n=div(sub(mul(add(Q(2*k+22),w),l),mul(Q(k+21),p)),Q(k+1));[p,l]=[l,n];}
 let v=Q(0);
 for(let k=0;k<row.d.length;k++){let c=Q(0);for(let j=0;j<=k;j++)c=add(c,mul(Q(j+1),Ls[k-j]));v=add(v,div(mul(absQ(parse(row.d[k])),c),Q(bn(k+23,23))));}
 return v;
}
const assert=(a,b)=>{if(!a)throw Error(b)};
const ok=(a,b)=>cmp(a,b)<0, pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)), absQ=x=>[abs(x[0]),x[1]], parse=x=>Q(...x.split("/"));
const fac=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
const bn=(n,k)=>fac(n)/(fac(k)*fac(n-k));
function expbounds(x,N=80){let u=Q(1),s=u;
 for(let j=1;j<=N;j++){u=div(mul(u,x),Q(j));s=add(s,u);}
 const next=div(mul(u,x),Q(N+1)), r=div(x,Q(N+2));
 if(!ok(r,Q(1)))throw Error("Taylor tail");
 return [s,add(s,div(next,sub(Q(1),r)))];
}
const expGt=(x,c,n=80)=>ok(c,expbounds(x,n)[0]);
const expLt=(x,c,n=80)=>ok(expbounds(x,n)[1],c);
function jacobiSigns(nu,N,B){
 let p=Q(0),d=Q(1),out=[];
 for(let j=0;j<N;j++){let q=sub(mul(sub(Q(nu+4*j),B),d),mul(Q(2*j*(nu-2+2*j)),p));
  out.push(sign(q));[p,d]=[d,q];}
 return out;
}
const pd=(nu,n,b)=>jacobiSigns(nu,n,b).every(x=>x>0);
const U=parse("17667499405165533284253891472504490468268994546271/10000000000000000000000000000000000000000000000000000000");
const T=mul(U,Q(99,100)), lo=mul(Q(307823,25000),sq(Q(110,111))), hi=Q(3576427,100000);
const cov=mul(U,Q((2n**44n)*fac(22))), band=mul(Q(3,4),hi);
assert(ok(lo,Q(121,10))&&ok(Q(121,10),Q(49,4))&&ok(Q(32),hi)&&ok(hi,Q(36)),"shortest reciprocal band subset");
assert(ok(pow(mul(Q(43,4),hi),11),cov)&&ok(cov,pow(Q(400),11)),"modern tau > 43; tau40 bound a<40");
const DNr=div(pow(Q(43,8),22),mul(U,Q(fac(22))));
assert(ok(Q(589,100),DNr),"incumbent denominator/numerator ratio");
assert(pd(44,4,band)&&pd(43,4,band),"degree <=8 full modern: pointwise and line");
assert(pd(44,28,Q(147,16))&&pd(43,26,Q(147,16)),"degree <=56 pointwise and <=52 line low slice");
assert(pd(43,27,Q(228,25))&&pd(44,3,Q(31))&&pd(43,3,Q(30)),"narrow line low slice; cubic/lower basis cushions");
const a0=Q(121,40), a1=Q(35,4);
const spec0=spectral(a0,mul(Q(3),a0),"a=121/10"),spec1=spectral(a1,mul(Q(3),a1),"a=35",12);
assert(spec0.first.d===66&&spec0.first.negativeLeading[0]===30&&spec1.first.d===12,"mandatory first-positive degree");
const K2=s=>add(add(Q(1),div(sq(sub(Q(22),div(s,Q(2)))),Q(22))),div(sq(add(sub(Q(253),mul(Q(23,2),s)),div(sq(s),Q(8)))),Q(253)));
const Hplus=s=>mul(add(Q(1),div(s,Q(4))),add(add(Q(1),div(sq(add(Q(22),div(s,Q(2)))),Q(22))),div(sq(add(add(Q(253),mul(Q(23,2),s)),div(sq(s),Q(8)))),Q(253))));
assert(ok(div(mul(Q(2),K2(Q(8))),expbounds(Q(4),16)[0]),Q(24,5)),"first half-pair credit high band");
assert(ok(mul(mul(Q(4,10n**9n),Hplus(Q(54))),pow(Q(3,4),22)),Q(1,1000))&&expGt(Q(22),Q(10n**9n)),"all higher odd half-pair credits high band");
const shiftCost=Q(4801,1000);
assert(ok(mul(Q(99,100),shiftCost),DNr),"high band cannot pay its origin");
const R=w=>add(add(add(pow(w,3),mul(Q(6),sq(w))),mul(Q(249),w)),Q(748));
assert(eq(Q(-748),add(add(add(Q(97152),Q(-150*2024)),Q(7425*44)),Q(-121000)))&&144-150===-6&&-6624+150*92-7425===-249,"cubic Fourier mapping");
function eq(x,y){return cmp(x,y)===0}
assert(expLt(Q(145,8),Q(75000000))&&ok(Q(65000),R(Q(145,4))),"strict shifted negative dominant term");
assert(expGt(Q(45,2),Q(5n*10n**9n))&&expGt(Q(70,3),Q(100)),"45-line Gaussian and tail");
const Hline=mul(Q(200,99),mul(R(Q(45)),Q(2,10n**10n)));
assert(ok(Hline,Q(1,20000))&&ok(add(Hline,Q(-17,20000)),Q(-1,1250)),"line difference < -.0008");
assert(expGt(Q(35,8),Q(75))&&ok(R(Q(35,4)),Q(4100))&&expGt(Q(315,8),Q(10n**15n))&&ok(R(Q(315,4)),Q(600000)),"half-axis low terms");
assert(expGt(Q(35,2),Q(30000000))&&ok(R(Q(35)),Q(60000))&&expGt(Q(35),Q(100)),"ordinary axial low terms");
assert(ok(add(mul(Q(2,75),Q(4100)),Q(1)),Q(148)),"axis difference >600");
assert(ok(mul(Q(200,99),Q(60000,30000000)),Q(1)),"axis difference <749");
assert(expGt(Q(115,2),Q(10n**24n),192)&&expGt(Q(255,2),Q(10n**54n),330)&&expGt(Q(465,2),Q(10n**100n),540)&&expGt(Q(84),Q(2),132),"ordinary Fourier exponential bounds");
assert(eq(Q(465),add(Q(45),mul(Q(35),Q(3*4))))&&ok(Q(83,465),Q(1,5)),"polynomial tail monotonic envelope");
const Fline=add(add(add(Q(124,5n*10n**13n),Q(4,10n**22n)),Q(6,10n**31n)),Q(2,10n**24n));
assert(ok(Fline,Q(3,10n**12n)),"ordinary line finite-term bound");
const etaMax=div(Q(3,10n**12n),Q(1,1250)), axisCred=mul(Q(749),etaMax);
assert(ok(axisCred,Q(3,10n**6n))&&ok(Q(13,1000),div(Q(13,10),Q(99))),"gain gate");
function verifySource(carrier){
 const row=carrier["48"];
 assert(row.n===48&&String(row.tau)==="40"&&String(row.gap)==="0"&&String(row.target)==="0"&&row.d.length===84,"frozen Fourier source header");
 for(const [w,hi] of [[45,Q(31,5000)],[115,Q(200)],[255,Q(3n*10n**23n)],[35,Q(11,100)],[140,Q(200000)],[315,Q(4n*10n**34n)]]){
  const q=oldQ(row,Q(w));assert(sign(q)>=0&&ok(q,hi),"frozen exact q("+w+")");
 }
 assert(ok(Q(13,10),oldQ(row,Q(0)))&&ok(oldQAbsBound(row,Q(465)),Q(5n*10n**75n)),"origin and positive coefficient tail envelope");
 assert(expGt(Q(70),Q(10n**29n),200)&&expGt(Q(315,2),Q(10n**67n),400),"plain axis tail exponents");
 assert(ok(add(add(Q(22,3n*10n**9n),Q(4,10n**24n)),Q(3,10n**24n)),Q(1,10n**8n)),"plain extra axial mass");
}
const evidence={
 modernASafeBand:[str(lo),str(hi)],
 zeroOriginPointwiseCutoff:{fullBand:8,lowestSlice:56},
 zeroOriginLineAverageCutoff:{fullBand:8,lowestSlice:52},
 exactSameWidthFirstDegreeAt12p1:spec0.first.d,
 exactSameWidthFirstDegreeAt35:spec1.first.d,
 fullOddAxisCreditPerOriginUpper:str(shiftCost),
 jointCubicShiftScaleUpper:str(etaMax), jointCubicCreditUpper:str(axisCred)
};

/* Two-line exact family certificate for every cubic fixed-even one-sided refit at a=35. */
const boundsAdd=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],
 boundsSub=(x,y)=>[sub(x[0],y[1]),sub(x[1],y[0])],
 boundsScale=(x,q)=>sign(q)>=0?[mul(q,x[0]),mul(q,x[1])]:[mul(q,x[1]),mul(q,x[0])];
const eCache=new Map();
function expminus(t){
 let k=str(t);if(!eCache.has(k)){const [a,b]=expbounds(t,192);eCache.set(k,[div(Q(1),b),div(Q(1),a)]);}
 return eCache.get(k);
}
function phi(p,w){
 const a=[Q(1),sub(Q(44),w),add(sub(sq(w),mul(Q(92),w)),Q(2024)),
  add(sub(add(mul(Q(-1),pow(w,3)),mul(Q(144),sq(w))),mul(Q(6624),w)),Q(97152))];
 return p.reduce((s,x,i)=>add(s,mul(x,a[i])),Q(0));
}
const Pbase=[[[1],[-5,"1/10"],[25,-1,"1/100"]],
 [[-40,1],[200,-9,"1/10"],[-1000,65,"-7/5","1/100"]]]
 .map(t=>t.map(p=>p.map(x=>parse(String(x)))));
function Dinterval(p,b){
 let X=[phi(p,Q(b)),phi(p,Q(b))];
 for(const [ax,s] of [[Q(35),2],[Q(140),2],[Q(35,4),-2],[Q(315,4),-2]]){
   const u=boundsScale(expminus(div(ax,Q(2))),mul(Q(s),phi(p,add(Q(b),ax))));
   X=boundsAdd(X,u);
 }
 // Both omitted tails start at axial addition at least 875/4; coefficient 
 // l1 envelope < 10^9 (1+w)^3, pivot 57+875/4<300, geometric ratio <1/2.
 const err=Q(1,10n**22n);
 return [sub(X[0],err),add(X[1],err)];
}
assert(expGt(Q(875,8),Q(10n**45n),320)&&expGt(Q(60),Q(2)),"cubic matrix omitted tail");
assert(ok(mul(Q(8n*10n**9n,10n**45n),Q(300n**3n)),Q(1,10n**22n)),"tiny complete matrix tail");
const blocks=Pbase.map(t=>t.map(p=>boundsAdd(Dinterval(p,0),boundsScale(boundsSub(Dinterval(p,55),Dinterval(p,56)),Q(1,10)))));
for(let i=0;i<2;i++){
 const ds=[[Q(9,10),Q(3,5),Q(1)],[Q(21,5),Q(51,10),Q(73,10)]][i], [x,y,z]=blocks[i];
 assert(ok(ds[0],x[0])&&ok(mul(Q(-1),ds[1]),y[0])&&ok(y[1],ds[1])&&ok(ds[2],z[0])&&ok(sq(ds[1]),mul(ds[0],ds[2])),"two-line positive definite cubic block");
}
function verifyCubicFamilySource(carrier){
 const row=carrier["48"];
 for(const [w,hi] of [[Q(55),Q(3,2500)],[Q(90),Q(1,3)],[Q(195),Q(2n*10n**13n)],[Q(370),Q(2n*10n**45n)],
     [Q(259,4),Q(1,600)],[Q(539,4),Q(50000)],[Q(1099,4),Q(2n*10n**27n)]]){
  const q=oldQ(row,w);assert(sign(q)>=0&&ok(q,hi),"frozen cubic q("+str(w)+")");
 }
 assert(expLt(Q(55,2),Q(10n**12n),96)&&expLt(Q(28),Q(2n*10n**12n),100),"normalized polynomial Fourier tail");
 const f55=add(add(add(add(Q(3,2500),Q(2,90000000)),Q(4,10n**16n)),Q(4,10n**22n)),Q(2,10n**12n));
 const f56=add(add(add(Q(1,22500),Q(1,10n**10n)),Q(4,10n**18n)),Q(4,10n**12n));
 assert(ok(f55,Q(1,800))&&ok(f56,Q(1,20000))&&eq(div(add(Q(1,800),Q(1,20000)),Q(10)),Q(13,100000)),"whole cubic family below .00013");
}
evidence.wholeCubicFamilyAxisUpper="13/100000";

const report=(sourceVerified)=>{
 const out={...evidence,sourceVerified};if(typeof text==="function")text(out);else console.log(out);
};
if(typeof process==="object"&&process.argv[2]){
 Promise.all([import("node:fs"),import("node:crypto")]).then(([fs,crypto])=>{
   const raw=fs.readFileSync(process.argv[2]);
   const hash=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
   assert(hash==="44879553832570a7361404829978e92574b838ff","source Git blob identity");
   const input=JSON.parse(raw.toString("utf8"));verifySource(input);verifyCubicFamilySource(input);report(true);
 }).catch(e=>{console.error(e);process.exitCode=1;});
}else if(typeof carrier==="object"){
 verifySource(carrier);verifyCubicFamilySource(carrier);report(true);
}else report(false);
