// Standalone Node.js 18+ exact replay. No dependencies or network.
const assert=require("node:assert/strict");
const xBasis=[[429,888,722,759,824,575,430,0,513,403,842,0,341],[822,314,404,154,868,320,405,0,344,457,29,0,640],[19,586,348,459,557,0,689,0,718,495,0,0,138],[968,1022,223,554,830,118,533,0,733,864,616,0,910],[884,644,635,299,925,251,371,0,498,852,517,0,1012],[695,890,1015,403,397,583,516,0,494,399,229,0,562],[182,18,477,931,270,849,723,0,81,928,632,0,17],[302,291,844,994,528,35,161,0,535,896,788,0,585],[819,220,274,378,718,397,209,0,76,886,37,0,646],[551,911,315,715,775,688,599,0,875,474,872,0,600],[971,684,331,251,556,939,964,0,396,1013,975,0,204],[715,569,516,238,870,607,463,0,984,482,27,0,702],[576,872,739,197,891,42,878,0,364,690,863,0,106],[666,167,859,448,226,140,941,0,695,163,836,0,653],[508,898,253,399,504,779,549,0,423,986,174,0,801],[803,745,964,933,1020,515,527,0,70,186,67,0,363],[6,405,369,482,717,682,187,0,448,945,674,0,496],[4,1021,110,623,549,864,933,0,447,340,931,0,305],[975,385,232,645,903,368,424,0,766,674,976,0,858],[819,158,802,653,520,674,768,0,317,737,179,0,676],[371,569,134,645,579,298,349,0,102,674,36,0,858],[270,228,609,39,613,836,462,0,790,263,5,0,437],[76,178,869,271,1010,315,3,0,360,860,547,0,931],[349,101,418,539,228,392,974,0,365,383,735,0,553],[555,808,634,713,926,0,487,0,391,212,0,0,744],[196,718,370,794,241,331,735,0,586,378,83,0,964],[100,481,125,258,416,557,165,0,908,266,537,0,270],[483,1008,975,945,230,121,980,0,5,684,406,0,701],[340,396,224,594,448,727,382,0,468,284,761,0,231],[499,153,687,232,709,444,279,0,110,760,162,0,786],[569,511,635,727,380,422,808,0,949,911,608,0,112],[367,1004,61,107,314,42,260,0,692,881,597,0,518],[179,999,540,946,434,220,13,0,574,931,708,0,577],[436,163,176,497,389,343,998,0,836,700,597,0,80],[304,123,837,5,256,1021,971,0,394,533,493,0,719],[527,814,1001,507,313,970,777,0,328,1009,658,0,163],[287,432,44,378,1015,462,972,0,481,886,133,0,646],[248,840,809,43,196,147,175,0,181,848,741,0,372],[684,295,710,108,44,396,414,0,750,106,274,0,935],[255,369,384,639,700,961,164,0,401,342,152,0,208],[478,190,48,226,719,855,786,0,743,949,1008,0,69],[957,17,990,768,530,634,317,0,617,53,659,0,473],[530,960,50,47,630,686,291,0,288,324,470,0,116],[142,500,837,700,174,408,404,0,139,254,837,0,35],[891,437,709,962,684,813,21,0,402,412,336,0,288],[205,745,883,198,321,268,819,0,419,957,468,0,244],[32,640,69,757,171,620,826,0,1017,157,529,0,634],[701,845,321,1013,286,805,646,0,489,153,725,0,752],[987,972,452,809,149,323,1000,0,618,619,57,0,406],[789,215,53,299,999,32,398,0,137,852,864,0,1012],[884,486,708,602,763,849,883,0,726,351,89,0,178],[73,511,666,755,37,745,108,0,272,903,979,0,418],[205,135,395,212,230,0,420,0,856,689,0,0,713],[453,449,567,212,742,0,420,0,322,689,0,0,713],[990,361,284,254,35,124,660,0,37,480,810,0,787],[415,913,419,594,945,727,382,0,826,284,761,0,231],[255,725,198,372,730,724,554,0,623,47,466,0,792],[345,774,618,420,1013,158,703,0,939,138,908,0,487],[253,388,936,144,281,694,510,0,603,132,69,0,583],[498,714,576,584,518,364,181,0,658,83,561,0,865],[391,465,1001,817,143,199,800,0,723,554,74,0,726],[767,843,374,981,110,164,514,0,267,645,858,0,31],[803,165,875,1013,950,611,72,0,321,153,169,0,752],[839,81,782,931,206,61,723,0,209,928,181,0,17]];

const e=new Uint16Array(2046), l=new Int16Array(1024).fill(-1);let ell=1;for(let i=0;i<1023;i++){e[i]=ell;l[ell]=i;ell<<=1;if(ell&1024)ell^=0x409;}e.set(e.slice(0,1023),1023);
const mul=(a,b)=>a&&b?e[l[a]+l[b]]:0,pow=(a,n)=>a?e[((l[a]*n)%1023+1023)%1023]:(n===0?1:0),sq=x=>pow(x,2),div=(a,b)=>a?e[(l[a]-l[b]+1023)%1023]:0;
function trim(A){while(A.length&&!A[A.length-1])A.pop();return A;}
const plus=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)^(b[i]??0)));
function mult(a,b){if(!a.length||!b.length)return [];let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])c[i+j]^=mul(a[i],b[j]);return trim(c);}
const square=(a)=>a.length?Array.from({length:2*a.length-1},(_,i)=>i&1?0:sq(a[i/2])):[];
function rem(a,b){a=a.slice();while(a.length>=b.length){let s=a.length-b.length,c=div(a.at(-1),b.at(-1));for(let j=0;j<b.length;j++)a[s+j]^=mul(c,b[j]);trim(a);}return a;}
function gcd(a,b){while(b.length){let r=rem(a,b);a=b;b=r;}return a;}
function trans(a,b,c,k){let u=Array(a.length).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<=i;j++)if((i&j)===j)u[j]^=mul(pow(a[i],1<<k),mul(pow(b,i-j),pow(c,j)));return trim(u);}
function fromX(x){const t=Array(34).fill(0);t[33]=1;const z=plus(mult(square(x),x),t),y=Array(z.length).fill(0);for(let i=(z.length-1)>>1;i>=1;i--)y[i]=pow((z[2*i]??0)^(y[2*i]??0),512);
 for(let i=0;i<1024;i++)if((sq(i)^i)===(z[0]??0)){y[0]=i;break;}
 const w=plus(plus(square(y),y),z);if(w.length)throw Error("bad polynomial");return [x,trim(y)];}
function tau([x,y]){let t=Array(34).fill(0);t[33]=1;return [square(x),plus(square(y),t)];}
function ip([x,y],[a,b]){let d=plus(x,a);if(!d.length)return plus(y,b).length?1-x.length:x.length-1;
 const n=plus(plus(y,b),mult(mult(x,a),d));const h=Math.max(n.length-1,2*(d.length-1))-(gcd(n,square(d)).length-1);if((h-x.length-a.length+2)&1)throw Error("nonintegral");return (h-x.length-a.length+2)/2;}
function jets([x,y]){if(x.length===13){return [div(x[12],y[18]),div(mul(x[12],y[17]??0)^mul(x[11]??0,y[18]),sq(y[18]))];}if(x.length===15) return [0,div(x[14],y[21])];return [0,0];}
function det(vals){let A=vals.map(r=>r.map(BigInt)), n=A.length, d=1n;for(let i=0;i<n-1;i++){if(!A[i][i])return 0n;for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)A[j][k]=(A[i][i]*A[j][k]-A[j][i]*A[i][k])/d;d=A[i][i];}return A[n-1][n-1];}

function parity(n){let out=0n;while(n){n&=n-1n;out^=1n;}return out;}
function nullspace(rows,n){
 const piv=new Map();for(let x of rows){while(x){let k=x.toString(2).length-1;if(!piv.has(k)){piv.set(k,x);break;}x^=piv.get(k);}}
 let out=[];for(let i=0;i<n;i++)if(!piv.has(i)){
  let x=1n<<BigInt(i);
  for(let k=0;k<n;k++)if(piv.has(k)&&parity(piv.get(k)&x)) x^=1n<<BigInt(k);
  assert(rows.every(row=>!parity(row&x)));out.push(x);
 }
 return out;
}
const points=xBasis.map(fromX), G=points.map(a=>points.map(b=>ip(a,b))), kap=155;
let D=det(G),v2=0;assert(D>0n);while(!(D&1n)){v2++;D>>=1n;}assert.equal(v2,52);
assert.equal(G.length,64);for(let i=0;i<64;i++){assert.equal(G[i][i]%2,0);for(let j=0;j<64;j++)assert.equal(G[i][j],G[j][i]);}
const tags=points.map(a=>{const [m,n]=jets(a);return pow(n,4)^mul(kap,m);});
const pack=(a)=>a.reduce((r,x,i)=>r^((BigInt(x)&1n)<<BigInt(i)),0n);
const full=G.map(pack);
function pair(a,b){let sum=0n;for(let i=0;i<64;i++)if((a>>BigInt(i))&1n)sum^=full[i]&b;return parity(sum);}
function quad(x){let q=0;for(let i=0;i<64;i++)if((x>>BigInt(i))&1n){q^=(G[i][i]/2)&1;for(let j=0;j<i;j++)if((x>>BigInt(j))&1n)q^=G[i][j]&1;}return q;}
const K=nullspace(Array.from({length:10},(_,i)=>pack(tags.map(t=>t>>i))),64);assert.equal(K.length,54);
const RK=K.map(a=>pack(K.map(b=>pair(a,b))));const rad=nullspace(RK,K.length);assert.equal(rad.length,52);
const combine=(v)=>K.reduce((x,k,i)=>((v>>BigInt(i))&1n)?x^k:x,0n);
assert(rad.every(v=>quad(combine(v))===0));
const a=K.find(x=>K.some(y=>pair(x,y)));const b=K.find(y=>pair(a,y));assert.equal(quad(a),1);assert.equal(quad(b),1);assert.equal(quad(a^b),1);
// Degree-12 x must be polynomial. Enumerate leading sqrt(a=x12) modulo μ11;
// f_j denotes the squared-up odd Artin-Schreier condition at j.
const x=new Uint16Array(13), z=(j)=>{let r=j===33?1:0;for(let i=Math.max(0,Math.ceil((j-12)/2));i<=Math.min(12,j>>1);i++)r^=mul(sq(x[i]),x[j-2*i]);return r;};
const odd=j=>{let s=0;for(let t=j,r=0;t<=36;t*=2,r++)s^=pow(z(t),1<<((10-r)%10));return s;};
const roots=Array.from({length:1024},()=>[]);for(let i=0;i<1024;i++)roots[pow(i,8)^sq(i)].push(i);
let total=0,s13=0,s9=0;
for(let ui=0;ui<93;ui++){
 const U=e[ui], V=pow(mul(kap,pow(U,7)),256),a=x[12]=sq(U),b=x[10]=sq(V);
 x[9]=pow(a,-2);x[5]=mul(sq(b),pow(a,-4));x[3]=pow(a,-8);x[6]=div(1^mul(pow(b,3),pow(a,3)),pow(a,5));
 for(let w=0;w<1024;w++){
   total++;x[8]=w;x[1]=div(mul(sq(w),x[9])^mul(x[5],sq(b)),sq(a));
   x[4]=0;x[4]=pow(div(z(17)^pow(z(34),512),x[9]),512);
   x[2]=0;x[2]=div(sq(z(11))^z(22),sq(b));x[0]=0;
   if(sq(z(13))!==z(26))continue;s13++;
   const opts=roots[div(pow(z(9),4)^sq(z(18))^z(36),pow(x[9],4))];s9+=opts.length;
   for(let x0 of opts){x[0]=x0;let c=pow(x0,3),trace=0;for(let j=0;j<10;j++){trace^=c;c=sq(c);}if(trace)continue;
     assert(Array.from({length:18},(_,i)=>2*i+1).some(j=>odd(j)!==0),"height-12 counterexample");
   }
 }
}
const x16=Array(17).fill(0);for(const j of [1,2,4,8,16])x16[j]=1;
const exact=fromX(x16);assert.equal(exact[0].length-1,16);assert.deepEqual(exact[1].flatMap((a,i)=>a?[i]:[]),[3,4,5,6,9,10,12,16,17,18,20,24]);
console.log({basis:64,parentDet2AdicValuation:v2,index:4096,tagKernelDimension:K.length,restrictedRadicalDimension:rad.length,h12Cases:total,h12Passed13:s13,h12Passed9CandidateX0:s9,minimumSquared:16,centerDensity:2**26});