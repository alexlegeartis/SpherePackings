
/* 4D opposition-volume certificate and real eight-common-neighbor facet countercheck.
   Standard Node.js: node verify.mjs. Exact integer arithmetic, no optimizer. */
const G=(a,b)=>b?G(b,a%b):(a<0n?-a:a), abs=x=>x<0n?-x:x;
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d};const q=G(n,d);return[n/q,d/q]};
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), sub=(x,y)=>add(x,[-y[0],y[1]]), mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]), div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const pow=(x,k)=>Q(x[0]**BigInt(k),x[1]**BigInt(k)), sq=x=>pow(x,2);
const lt=(x,y)=>x[0]*y[1]<y[0]*x[1], eq=(x,y)=>x[0]*y[1]===y[0]*x[1], le=(x,y)=>!lt(y,x);
const must=(x,s)=>{if(!x)throw Error(s)};
const ZERO=Q(0), ONE=Q(1), str=x=>x.join('/');
function isqrt(n){
 if(n===0n)return 0n;
 let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){const s=(r+n/r)/2n;if(s>=r)return r;r=s;}
}
function sqrtBounds(x){
 const N=10n**9n,p=isqrt(x[0]*N*N/x[1]);
 const a=Q(p,N),b=Q(p+1n,N);must(le(sq(a),x)&&lt(x,sq(b)),"radical enclosure");
 return[a,b];
}
const rup=x=>sqrtBounds(x)[1];

const U=Q(8,5), delta=Q(3,125), rad=Q(501473,250000), s=Q(25147,50000), sax=Q(63,125), b=Q(127,200), eCap=Q(1,1000);
must(lt(sub(ONE,div(Q(2),sq(rad))),s)&&lt(sub(sq(rad),Q(4)),delta),"tight actual core geometry");
const hh=add(ONE,div(delta,Q(8)));
must(lt(div(rad,Q(2)),hh)&&lt(sq(mul(Q(2),rup(U))),sq(Q(253,100))),"radial rounding");
const qb=div(sub(add(sq(Q(253,100)),sq(rad)),Q(4)),mul(Q(2),mul(Q(253,100),rad)));
must(lt(qb,b),"additional center angular upper");
must(lt(div(add(s,div(eCap,Q(2))),sub(ONE,eCap)),sax),"projective absolute cosine");
const vo=Q(4,125); // .032 individually
must(lt(eCap,sq(vo))&&lt(mul(Q(12),eCap),sq(Q(11,100))),"opposition norm and sum");
must(lt(div(sq(add(b,vo)),sub(ONE,eCap)),Q(9,20)),"directional upper t^2 < .45");
must(lt(div(add(mul(Q(2),b),mul(vo,add(ONE,sq(b)))),sub(ONE,eCap)),Q(33,25)),"directional quartic perturbation");
const momentSlack=Q(33,500);
must(lt(mul(Q(9,20),mul(Q(33,25),Q(11,100))),momentSlack),"aggregate directional slack");
const c2=z=>sub(Q(9,16),mul(Q(3,4),sq(z))), c0=z=>sub(Q(1,8),div(sq(z),Q(4)));
const need=sub(mul(Q(12),c0(b)),momentSlack), req=div(sq(need),add(div(sq(c2(b)),c2(sax)),Q(5,16)));
const permitted=mul(Q(24),sub(sq(sax),Q(1,4)));
must(lt(ZERO,need)&&lt(permitted,Q(1,10))&&lt(Q(1,10),req),"outside through 2sqrt(8/5) impossible");
// Bernstein proof for convex P(sqrt(w))/w; multiply lower numerator by 3(t-1/4)(1-t^2).
const pol=[Q(7,16),Q(19,32),Q(-33,8),Q(1,2),Q(4)], left=Q(1,4), span=sub(sax,left);
const bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
const rp=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),ZERO);
const shifted=pol.map((_,j)=>rp(pol.slice(j),pol.slice(j).map((_,i)=>mul(Q(bin(j+i,j)),mul(pow(left,i),pow(span,j))))));
const bern=shifted.map((_,j)=>rp(shifted.slice(0,j+1),shifted.slice(0,j+1).map((_,i)=>Q(bin(j,i),bin(4,i)))));
must(bern.every(q=>lt(Q(1,100),q)),"pair-overlap global tangent convexity");
// Directed Machin/atan signs for complete 4D ball, one-cap, and contact pair formulas.
const ip=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])], im=(a,b)=>[sub(a[0],b[1]),sub(a[1],b[0])];
function ix(a,b){let p=[mul(a[0],b[0]),mul(a[0],b[1]),mul(a[1],b[0]),mul(a[1],b[1])];p.sort((x,y)=>lt(x,y)?-1:lt(y,x)?1:0);return[p[0],p[3]];}
const iv=q=>[q,q], is=(a,r)=>ix(a,iv(r)), ic=a=>ix(a,ix(a,a));
function atan(x,n=60){
 let p=x,r=ZERO;for(let i=0;i<n;i++){r=add(r,div(mul(Q(i%2?-1:1),p),Q(2*i+1)));p=mul(p,sq(x));}
 return[r,add(r,div(p,Q(2*n+1)))];
}
const ai=x=>[atan(x[0])[0],atan(x[1])[1]];
const PI=im(is(atan(Q(1,5)),Q(16)),is(atan(Q(1,239)),Q(4)));
must(lt(Q(157,50),PI[0])&&lt(PI[1],Q(22,7)),"pi brackets");
const a=sqrtBounds(sub(U,ONE)), bb=sqrtBounds(Q(1,3)), at=ai(a), bt=ai(bb);
const ball=is(ix(PI,PI),div(sq(U),Q(2)));
const cap=ix(PI,ip(is(at,div(sq(U),Q(2))),is(a,div(sub(Q(2),mul(Q(5),U)),Q(6)))));
const pair=is(ix(PI,ip(ip(is(im(at,bt),sq(U)),is(im(a,bb),sub(ONE,mul(Q(2),U)))),is(im(ic(a),ic(bb)),Q(1,3)))),Q(1,2));
const pd=t=>mul(div(PI[1],Q(4)),div(sq(sub(U,div(Q(2),add(ONE,t)))),sqrtBounds(sub(ONE,sq(t)))[0]));
const pdlo=t=>mul(div(PI[0],Q(4)),div(sq(sub(U,div(Q(2),add(ONE,t)))),sqrtBounds(sub(ONE,sq(t)))[1]));
must(lt(mul(Q(4),pair[1]),pdlo(Q(1,2)))&&lt(pd(sax),Q(7,100)),"quartic tangent positive slope and pair Lipschitz");
const virtualDebit=mul(mul(Q(22),mul(Q(7,100),Q(101,100))),eCap);
const restored=ip(im(ball,is(cap,Q(24))),is(pair,mul(Q(96),Q(977,1000))));
const Vlo=sub(restored[0],virtualDebit);
must(lt(Q(199,25),Vlo)&&lt(div(sq(PI[1]),Q(31,25)),Q(199,25)),"strict .620 local cell target");
must(lt(Q(79615,10000),restored[0]),"exact antipodal volume >7.9615");
must(lt(Q(79600,10000),Vlo),"approximate opposition volume >7.9600");
must(lt(add(sax,Q(1,2)),Q(101,100)),"quadratic opposition debit coefficient");
must(lt(mul(Q(2),vo),Q(1,2)),"at most 11 active pairs per unit direction");
// Each additional actual bisector height pays all its pair losses.
const R3=Q(31,40), h3=Q(99,200), r3=Q(77,100);
must(lt(sub(U,ONE),sq(R3))&&lt(sq(r3),sub(U,sq(hh)))&&lt(h3,sub(ONE,mul(hh,s))),"slice room");
must(lt(mul(Q(11),mul(sq(sub(R3,h3)),add(mul(Q(2),R3),h3))),mul(Q(4),pow(r3,3))),"sum of 11 pair derivative debits below one refund");
// Actual geometric triple coefficient. Use all exact closed E bins, not sampled inequalities.
const R=Q(8,5), beta=Q(17,50), Dmax=sub(U,Q(4,3)), pi0=Q(157,50);
must(lt(div(add(Q(4),delta),sub(Q(16),sq(add(Q(2),delta)))),beta),"tight G2 inverse simplex diagonal");
const dlo=E=>sub(U,div(Q(16),sub(Q(12),E)));
const dep=E=>div(sub(R,E),Q(16));
function upSquared(lo,hi){
 const m=sub(Q(1,2),div(hi,Q(8))),M=add(Q(1,2),div(hi,Q(8)));
 const al=div(sub(ONE,m),sub(ONE,mul(m,M)));
 const K=div(add(al,rup(add(sq(al),mul(Q(4),mul(beta,Dmax))))),Q(2));
 const D=dlo(hi), coef=sub(Q(2),div(hi,Q(2)));
 const detRat=div(add(Q(12),mul(Q(6),hi)),mul(sq(coef),sub(Q(8),div(hi,Q(2)))));
 const dim=div(pow(dep(lo),7),pow(dlo(lo),6));
 const boost=add(ONE,div(mul(beta,D),mul(Q(2),sq(K))));
 return mul(mul(sq(div(Q(768),mul(Q(105),pi0))),dim),mul(div(pow(K,4),sq(boost)),detRat));
}
const rel=Q(137,10000);
let mx=ZERO, mxj=-1;
for(let j=0;j<1600;j++){
 const v=upSquared(Q(j,1000),Q(j+1,1000));must(lt(v,sq(rel)),"continuous E ratio envelope at "+j);
 if(lt(mx,v)){mx=v;mxj=j;}
}
must(lt(mul(rel,Q(5,3)),Q(23,1000)),"triple sum debit below .023 pair sum");
// At most five third centers per pair by projected separation. E_pair is allowed to vary.
const perp=sub(add(Q(4),delta),div(sq(sub(Q(4),div(R,Q(2)))),add(Q(12),mul(Q(4),delta))));
const normal=div(sq(add(R,delta)),Q(4));
must(lt(add(perp,normal),Q(4)),"angular projection third-center count <=5");
const shell={oppositionSquareSum:"1/250",exactAntipodalVolume:"7.9615",nearAntipodalVolume:"7.9600",conditionalTargetDensity:".620",maxRatioBin:mxj,intervalCount:1600,
 convexBernstein:bern.map(str),projectionCapSquaredSum:str(add(perp,normal))};

/* Actual 8-common-neighbor facet pressure test, in Z[sqrt(2)] then rational scaling. */
const zA=(a,b)=>[a[0]+b[0],a[1]+b[1]],zM=(a,b)=>[a[0]*b[0]+2n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]], zN=a=>[-a[0],-a[1]], z=(x)=>[BigInt(x),0n], Z=z(0);
function zSign(x){
 const [a,b]=x;if(a>=0n&&b>=0n)return a||b?1:0;if(a<=0n&&b<=0n)return -1;
 const comp=a*a-2n*b*b;return a>0n?(comp>0n?1:-1):(comp>0n?-1:1);
}
function q2(a,b=1n){let d=G(G(a[0],a[1]),b);return [a[0]/d,a[1]/d,b/d];}
const q2a=(a,b)=>q2(zA(zM([a[0],a[1]],z(b[2])),zM([b[0],b[1]],z(a[2]))),a[2]*b[2]);
const q2m=(a,b)=>q2(zM([a[0],a[1]],[b[0],b[1]]),a[2]*b[2]);
const q2n=a=>[-a[0],-a[1],a[2]];
const key=(x,y,t)=>4096*x+64*y+t;
const pmap=(terms)=>new Map(terms.map(([i,j,k,a,b=0n])=>[key(i,j,k),[BigInt(a),BigInt(b)]]));
function pAdd(a,b){let c=new Map(a);for(let [k,v] of b)c.set(k,zA(c.get(k)??Z,v));return c;}
function pMul(a,b){let c=new Map;for(let [i,x] of a)for(let [j,y] of b)c.set(i+j,zA(c.get(i+j)??Z,zM(x,y)));return c;}
function pScale(a,s){return new Map([...a].map(([k,x])=>[k,zM(x,s)]));}
const prm=(u,x,y)=>pAdd(pmap([[0,0,0,1617]]),pAdd(pScale(pAdd(pMul(x,x),pMul(y,y)),z(-784)),pScale(pMul(u,u),z(-1617))));
const nc1=prm(pmap([[1,0,0,1]]),pmap([[0,1,0,1],[0,0,1,1]]),pmap([[0,1,0,1]]));
const uu=[3n,-2n], L=[2n,-1n];
const nc2=prm(pmap([[1,0,0,...uu]]),pmap([[0,0,0,1],[1,0,0,...zN(uu)],[0,1,0,...zN(L)]]),
 pmap([[0,0,0,1],[1,0,0,...zN(uu)],[0,0,1,...zN(L)]]));
const jac=zM(uu,zM(L,L));
const facts=[1n];for(let k=1;k<=40;k++)facts.push(facts.at(-1)*BigInt(k));
function integral(p,d){let v=Z,D=facts[d+3];for(let [b,c] of p){
 let u=b>>12,w=(b>>6)&63,r=b&63;
 let mul0=D/facts[u+w+r+3]*facts[u]*facts[w]*facts[r];
 v=zA(v,zM(c,z(mul0)));
 }return [v,D];}
const vol=q2(zA(z(2),zN(jac)),6n); // quadrant domain volume: two standard simplexes minus corner
let pow1=pmap([[0,0,0,1]]),pow2=pow1, integralF=q2(Z);
for(let k=0;k<=15;k++){
 let [a,D]=integral(pow1,2*k),[b,B]=integral(pow2,2*k);
 must(D===B,"common simplex factorial");
 let V=zA(zM(z(2),a),zN(zM(jac,b)));
 const num=zM(V,z(BigInt(k+1)*48n*48n));
 integralF=q2a(integralF,q2(num,D*97n*97n*(3201n**BigInt(k))));
 if(k<15){pow1=pMul(pow1,nc1);pow2=pMul(pow2,nc2);}
}
const fbase=q2a(integralF,q2n(q2m(vol,q2(z(624),1000n))));
must(zSign([fbase[0],fbase[1]])>0,"mean angle density >.624");
// Exact legal eight-common frame and its uniform saturation barrier.
must(lt(Q(16,49),Q(1,3))&&lt(sub(div(Q(33,49),sqrtBounds(Q(2))[0]),Q(16,49)),Q(1,3)),"all transverse pair cosines strictly below 1/3");
must(lt(sq(Q(4,7)),Q(33,98)),"support min is 4/7 by concavity");
must(lt(div(sub(sq(Q(9,4)),Q(2)),Q(6)),Q(4,7))&&lt(div(sub(sq(Q(9,4)),Q(4)),Q(4)),Q(2)),"no other common neighbor within 9/4");
must(lt(Q(9,16),Q(31,50))&&lt(Q(31,50),Q(624,1000)),"rest of facet charge stays positive under trimming");
function z2decimal(v){const S=10n**100n, T=isqrt(2n*S*S);return Number(((v[0]*S+v[1]*T)*10n**15n)/(v[2]*S))/1e15;}
const pressure={eightCommonExact:true,additionalCommonWithin:"9/4 excluded",target:".620",averageAngularKernelStrictLower:".624",polynomialApproxDiagnostic:z2decimal(integralF)/z2decimal(vol),degree:15};
must(lt(s,Q(17,32)),"unique antipodal partner at chord cutoff 1/2");
const receipt={shell,pressure};if(typeof text==="function")text(receipt);else console.log(receipt);