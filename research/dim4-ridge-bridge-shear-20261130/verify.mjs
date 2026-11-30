
/* 4D D4 ridge-and-hull certificate and small near-orthogonal eight-guard endpoints.
   Standard Node.js: node check.mjs; same code runs in hosted V8. No optimizer. */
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
const K2=Q(283,200),K8=Q(283,100),K48=Q(693,100),K24=Q(111,50);
must(lt(Q(2),sq(K2))&&lt(Q(8),sq(K8))&&lt(Q(48),sq(K48))&&lt(Q(24),pow(K24,4)),"radical constants");
const bOf=s=>div(s,add(Q(2),s));
const gain=s=>mul(Q(4,3),bOf(s));
function loss(s,U){
 const b=bOf(s),c=sub(ONE,b), T=add(b,mul(Q(2),U)), N=add(mul(Q(2),b),mul(mul(Q(2),K2),U));
 const a=sub(c,mul(mul(Q(2),K2),U)), R=div(sq(N),a);
 must(lt(ZERO,a)&&lt(mul(Q(2),T),c),"positive-strip denominators");
 const J=sq(add(mul(K8,b),mul(K48,U))), M=mul(J,add(div(T,sq(c)),div(mul(Q(5,12),sq(T)),pow(c,3))));
 const u=mul(K2,rup(add(sq(div(s,Q(5))),sq(U)))), d=sub(ONE,u);
 must(lt(ZERO,d),"positive hull radius");
 const B=add(mul(K24,div(u,d)),mul(K2,rup(add(sq(b),sq(U)))));
 return add(add(R,M),mul(Q(8),pow(B,4)));
}
function ledger(lo,hi,U,margin){
 let min=null,j=null;
 for(let i=lo;i<hi;i++){
 const v=sub(gain(Q(i,1000)),loss(Q(i+1,1000),U));
 must(lt(margin,v),"whole interval margin "+i);
 if(min===null||lt(v,min)){min=v;j=i;}
 }
 return [lo,hi,str(U),str(margin),j];
}
const gate=[
 ledger(30,155,Q(1,48),Q(39,5000)),
 ledger(30,160,Q(1,48),Q(31,5000)),
 ledger(30,140,Q(1,40),Q(17,10000))
];
const witnessSigma=Q(61,500);
must(lt(Q(88,10000),sub(gain(witnessSigma),loss(witnessSigma,Q(1,40)))),"material witness volume >8.0088");
// Ideal root/facet/contact geometry. Integer root coordinates are 2r_i.
const e=i=>Array.from({length:4},(_,j)=>i===j?1n:0n), signs=[];
for(let bits=0;bits<16;bits++)signs.push(Array.from({length:4},(_,i)=>bits>>i&1?1n:-1n));
const R=Array.from({length:4},(_,i)=>[-2n,2n].map(s=>e(i).map(x=>s*x))).flat().concat(signs);
const dot=(x,y)=>x.reduce((s,v,j)=>s+v*y[j],0n);
const adjacency=(d)=>R.map(x=>R.map(y=>x!==y&&dot(x,y)===d?1n:0n));
const A=adjacency(2n), O=adjacency(0n);
must(A.every(row=>row.reduce((a,b)=>a+b,0n)===8n)&&O.every(row=>row.reduce((a,b)=>a+b,0n)===6n),"graph degrees");
const I=R.map((_,i)=>R.map((_,j)=>i===j?1n:0n));
const mm=(X,Y)=>X.map(row=>Y[0].map((_,i)=>row.reduce((s,x,j)=>s+x*Y[j][i],0n)));
let W=I;for(let v of [8n,4n,0n,-2n,-4n])W=mm(W,A.map((r,i)=>r.map((x,j)=>x-v*I[i][j])));
must(W.every(r=>r.every(x=>x===0n)),"exact Laplacian spectral cap");
// Each ideal cell vertex has three opposite pairs in its six-vertex dual octahedron.
const V=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let s of [-1n,1n])for(let t of [-1n,1n])V.push(e(i).map((x,k)=>s*x+t*e(j)[k]));
const pc=V.map(v=>{
 const is=R.map((r,i)=>dot(r,v)===2n?i:-1).filter(i=>i>=0);
 let n=0;for(let i of is)for(let j of is)if(i<j&&R[i].every((x,k)=>x+R[j][k]===2n*v[k]))n++;
 must(is.length===6&&n===3,"corner match");return is;
});
must(R.every((_,i)=>pc.filter(is=>is.includes(i)).length===6),"six incidences each root");
const seen=new Set(), components=[];
for(let i=0;i<24;i++)if(!seen.has(i)){
 const queue=[i];seen.add(i);for(let j=0;j<queue.length;j++)for(let q=0;q<24;q++)if(O[queue[j]][q]&&!seen.has(q)){seen.add(q);queue.push(q);}
 components.push(queue.length);
}
must(String(components)==="8,8,8","three orthoplex components");
// General eight-guard cap and corner inequalities, and a two-axis shear specialization.
const k=Q(1,125), J=sub(ONE,mul(Q(3),k)), C=sub(ONE,mul(Q(4),k));
const d=sub(ONE,div(mul(Q(3),sq(k)),J));
must(lt(Q(999,1000),d),"guard determinant > .999");
must(lt(add(div(Q(8),pow(sub(ONE,sq(k)),3)),div(Q(24),J)),Q(33)),"guard quadratic debit <33k^2");
must(lt(Q(29,100),mul(Q(1,3),mul(Q(999,1000),mul(pow(C,3),J)))),"guard linear gain >.29k");
must(lt(Q(1,40),sub(Q(29,100),mul(Q(33),k))),"guard net >k/40");
must(lt(add(ONE,mul(Q(3),k)),sub(Q(2),mul(Q(3,2),k))),"new apex respects known slabs");
const rho=div(k,Q(10000)),c=Q(201,100);
must(le(div(rho,Q(4)),Q(1,100))&&lt(add(add(add(mul(Q(4),c),mul(mul(Q(6),sq(c)),rho)),mul(mul(Q(4),pow(c,3)),sq(rho))),mul(pow(c,4),pow(rho,3))),Q(13)),"perturbed guard scaling");
must(lt(add(Q(204,10000),mul(Q(13,1000000),k)),Q(1,40)),"perturbed net >k/100");
const s=Q(3,25);
must(lt(sq(Q(99,100)),sub(ONE,sq(s)))&&lt(mul(add(Q(800,199),Q(400,297)),s),Q(33,50)),"two-shear positive through 0.12");
const half=Q(1,2);
const Ycore=(u)=>add(sub(Q(8),div(mul(Q(4,3),sq(u)),sub(ONE,sq(u)))),div(mul(Q(16,3),pow(u,4)),mul(sub(ONE,u),pow(add(ONE,u),3))));
must(eq(Ycore(half),Q(628,81))&&lt(mul(sq(Ycore(half)),Q(3,4)),Q(64)),"unrepaired 2x2 shear core strictly below 8");
// Literal shell beyond d<=1/48. Exact seven-facet-plane criterion not used.
const step=Q(3,500), c0=div(sub(ONE,sq(step)),add(ONE,sq(step))), s0=div(mul(Q(2),step),add(ONE,sq(step)));
const lam=Q(203,100), mu=Q(20001,10000);
const qdot=(x,y)=>x.reduce((s,v,j)=>add(s,mul(v,y[j])),ZERO);
const qdist=(x,y)=>qdot(x.map((v,j)=>sub(v,y[j])),x.map((v,j)=>sub(v,y[j])));
const Y=R.map((r,i)=>{
 const w=r.map(v=>Q(v,2n));if(i>=4)return w.map(x=>mul(mu,x));
 return w.map((x,j)=>mul(lam,j===2?s0:mul(c0,x)));
});
for(let i=0;i<24;i++){
 must(lt(Q(4),qdot(Y[i],Y[i]))&&lt(qdot(Y[i],Y[i]),Q(6)),"witness strict distances from anchor");
 must(lt(qdist(Y[i],R[i].map(v=>Q(v))),sq(Q(1,16))),"witness exclusion radius error");
 for(let j=0;j<i;j++)must(le(Q(4),qdist(Y[i],Y[j])),"witness real separation");
}
must(eq(add(mul(Q(4),sub(lam,Q(2))),mul(Q(20),sub(mu,Q(2)))),witnessSigma),"witness outward mass");
const d2=mul(Q(8),sub(ONE,c0));
must(lt(sq(Q(1,48)),d2)&&lt(d2,sq(Q(1,40))),"witness optimal angular interval");
const centre=Y[0].map((_,i)=>div(Y.reduce((s,r)=>add(s,r[i]),ZERO),Q(24)));
const missing=Y[6].map((v,i)=>sub(mul(Q(2),centre[i]),v));
must(!Y.some(p=>p.every((v,i)=>eq(v,missing[i]))),"witness not centrally symmetric");
must(lt(Q(289,100),Q(3))&&lt(Q(16,5),sq(Q(31,16))),"no outside site within sqrt(6)");
must(lt(mul(s0,Q(49,40)),Q(3,200)),"cropped caps all shrink pointwise");
// Exact unperturbed D4 crop, as in the independently archived 0322 replay.
const ip=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])], im=(a,b)=>[sub(a[0],b[1]),sub(a[1],b[0])];
function ix(a,b){let p=[mul(a[0],b[0]),mul(a[0],b[1]),mul(a[1],b[0]),mul(a[1],b[1])];p.sort((x,y)=>lt(x,y)?-1:lt(y,x)?1:0);return[p[0],p[3]];}
const iv=q=>[q,q], is=(a,r)=>ix(a,iv(r)), ic=a=>ix(a,ix(a,a));
function atan(x,n=36){
 let p=x,r=ZERO;for(let i=0;i<n;i++){r=add(r,div(mul(Q(i%2?-1:1),p),Q(2*i+1)));p=mul(p,sq(x));}
 return[r,add(r,div(p,Q(2*n+1)))];
}
const ai=x=>[atan(x[0])[0],atan(x[1])[1]];
const PI=im(is(atan(Q(1,5)),Q(16)),is(atan(Q(1,239)),Q(4))), R2=Q(3,2);
const al=sqrtBounds(sub(R2,ONE)), be=sqrtBounds(Q(1,3)), at=ai(al), bt=ai(be);
const ball=is(ix(PI,PI),div(sq(R2),Q(2)));
const cap=ix(PI,ip(is(at,div(sq(R2),Q(2))),is(al,div(sub(Q(2),mul(Q(5),R2)),Q(6)))));
const pair=is(ix(PI,ip(ip(is(im(at,bt),sq(R2)),is(im(al,be),sub(ONE,mul(Q(2),R2)))),is(im(ic(al),ic(be)),Q(1,3)))),Q(1,2));
const T0=ip(im(ball,is(cap,Q(24))),is(pair,Q(96)));
must(lt(T0[1],Q(7907,1000))&&lt(mul(Q(2,3),div(PI[1],sqrtBounds(Q(2))[0])),Q(3,2)),"ideal crop and cap derivative upper");
must(lt(add(Q(7907,1000),mul(Q(3,4),witnessSigma)),Q(8)),"actual nonaffine cropped cell <8");
must(lt(sq(Q(54,25)),Q(6))&&lt(sq(Q(173,100)),Q(3))&&lt(Q(77,25),sq(Q(893,500))),"all table branches automatically exactly 24 inside sqrt(6)");
const out={gate,guard:{maxGramError:"1/125",net:"k/40",nearCoordinates:"k/10000",nearNet:"k/100",twoAxis:"3/25"},
 witness:{outwardSum:str(witnessSigma),angularSquared:str(d2),fullVolumeLower:"8.0088",cropUpper:"7.9985",pairs:276}};
if(typeof text==="function")text(out);else console.log(out);