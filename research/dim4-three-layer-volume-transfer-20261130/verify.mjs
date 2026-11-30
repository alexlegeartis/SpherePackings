import assert from "node:assert/strict";
// Rational checks; numbers are converted to floating point only for the final diagnostics.
function gcd(a,b){a=a<0n?-a:a;for(;b;){const r=a%b;a=b;b=r}return a}
function to(v){if(Array.isArray(v))return v;const [a,b="1"]=String(v).split("/");return [BigInt(a),BigInt(b)]}
function rat(a,b){if(b<0n){a=-a;b=-b}const d=gcd(a,b);return [a/d,b/d]}
const add=(a,b)=>{a=to(a);b=to(b);return rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1])};
const neg=a=>{a=to(a);return [-a[0],a[1]]};
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>{a=to(a);b=to(b);return rat(a[0]*b[0],a[1]*b[1])};
const div=(a,b)=>{b=to(b);return mul(a,rat(b[1],b[0]))};
const sq=a=>mul(a,a),sum=A=>A.reduce(add,to(0));
const lt=(a,b)=>{a=to(a);b=to(b);return a[0]*b[1]<b[0]*a[1]};
const le=(a,b)=>!lt(b,a),eq=(a,b)=>le(a,b)&&le(b,a);
const val=x=>Number(x[0])/Number(x[1]);
const show=x=>x.map(String).join("/");
const w=["401/100","1199/200","1199/200"].map(to);
const norm=x=>sum(x.map((t,i)=>mul(w[i],sq(t))));
assert(eq(sum(w),16));

// Collar constants. a_e >= a-3eps/2 provided 3a-(5/4)eps > 4.
assert(lt(2,sq("10/7")));
assert(lt(6,sq("49/20")));
assert(lt(add(mul(2,"10/7"),"49/20"),"16/3"));
const eps=to("1/2500");
assert(lt(sq("7/5"),2));
assert(lt(4,sub(mul(3,"7/5"),mul("5/4",eps))));
assert(lt(mul(3,eps),"1/500"));
assert(lt(add(add(1,"49/40"),div(eps,4)),3));
const m=add(1,mul(3,eps)),v=div(8,sq(sq(m)));
assert(lt("7961/1000",v));
assert(lt(div(sq("355/113"),"31/25"),v)); // pi < 355/113

// Covering: nearest integer and body-center swap by x -> .5-x.
// Restrict to sum w_i x_i<=4 and maximize convex norm over cut cube vertices.
const C=[];
for(let mask=0;mask<8;mask++){
 const v=[0,1,2].map(i=>to(mask>>i&1?"1/2":"0"));
 if(le(sum(w.map((x,i)=>mul(x,v[i]))),4))C.push(v);
}
for(let i=0;i<3;i++)for(let m=0;m<4;m++){
 const v=Array(3).fill(to(0));const j=(i+1)%3,k=(i+2)%3;
 for(const [pos,bit] of [[j,0],[k,1]])if(m>>bit&1)v[pos]=to("1/2");
 v[i]=div(sub(4,add(mul(w[j],v[j]),mul(w[k],v[k]))),w[i]);
 if(le(0,v[i])&&le(v[i],"1/2"))C.push(v);
}
const cover=C.map(norm).reduce((a,b)=>lt(a,b)?b:a,to(0));
assert(lt(cover,2));
const near=sq("20161/10000");

// Anything relevant in a same layer has |each coordinate|<1.5, and
// for a cross shift in [0,.5]^3 the tested distances < cover+2<4
// require |relative coordinate|<1, so the following box is complete.
const pts=[];for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)for(let z=-3;z<=3;z++){
 if((x-y)%2!==0||(y-z)%2!==0)continue;
 pts.push([x,y,z].map(k=>rat(BigInt(k),2n)));
}
const horizontal=pts.filter(v=>v.some(t=>!eq(0,t))).map(norm);
const sizeH=horizontal.filter(d=>lt(d,6)),minH=horizontal.reduce((a,b)=>lt(a,b)?a:b,to(12));
assert(eq(minH,4));assert.equal(sizeH.length,14);
assert.equal(sizeH.filter(d=>le(d,near)).length,10);
const y0=div(sub(add(w[1],w[2]),w[0]),mul(4,w[1]));
assert(eq(y0,"399/1199"));
const shiftA=[to("1/2"),add(y0,"1/1000"),to(0)],shiftB=["0","1/3","1/3"].map(to);
function gap(s,expected,needed){
 const d=pts.map(v=>norm(v.map((x,i)=>sub(x,s[i])))),m=d.reduce((a,b)=>lt(a,b)?a:b,to(4));
 assert(le(m,cover));
 const h2=sub(4,m);assert(lt(2,h2));assert(le(h2,4));
 const n=d.filter(x=>lt(x,add(m,2))),nnear=n.filter(x=>le(add(h2,x),near));
 assert(!d.some(x=>eq(x,add(m,2))));assert.equal(n.length,expected);assert.equal(nnear.length,needed);
 return {h2,n:n.length,near:nnear.length,norms:n.map(l=>add(l,h2)).sort((a,b)=>lt(a,b)?-1:lt(b,a)?1:0)};
}
const A=gap(shiftA,6,4),B=gap(shiftB,5,3);
assert(!eq(A.h2,B.h2));
// 2s_A not in BCC: first coordinate one so all must be integers.
assert(!eq(mul(2,shiftA[1]),0)&&lt(mul(2,shiftA[1]),1));
const det3sq=div(w.reduce(mul,to(1)),4);
assert(lt(64,mul(det3sq,A.h2)));
assert(lt(64,mul(det3sq,B.h2)));
const profiles=[{count:25,near:17,V:Math.sqrt(val(det3sq))*(Math.sqrt(val(A.h2))+Math.sqrt(val(B.h2)))/2},{count:26,near:18,V:Math.sqrt(val(mul(det3sq,A.h2)))}];
console.log(JSON.stringify({coverRadiusSquared:show(cover),localStableVolumeBound:val(v),gapASquared:show(A.h2),gapBSquared:show(B.h2),crossA:A.norms.map(show),crossB:B.norms.map(show),profiles}));
