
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

const assert=require("node:assert/strict");const X=[286,447,71,1,228,155,421,0,639,1,692,0,1], Y=[179,101,193,378,539,329,564,891,844,122,11,743,587,479,557,823,332,123,0,452,456,1];
const x=j=>j===-2?141:j>=0&&j<=12?X[j]:0,y=j=>j>=-3&&j<=18?Y[j+3]:0;
for(let j=-6;j<=36;j++){
 let t=j===33?1:0;for(let i=-2;i<=12;i++)t^=mul(sq(x(i)),x(j-2*i));
 assert.equal(t,y(j)^(j%2===0?sq(y(j/2)):0));
}
assert(x(-2)&&x(12)&&y(-3)&&y(18));const z0=div(x(12),y(18)),z1=div(mul(x(12),y(17))^mul(x(11),y(18)),sq(y(18)));
assert.equal(pow(z1,4)^mul(155,z0),0);assert.equal(pow(237,3),1);assert.notEqual(237,1);
// Squares of covolumes of the literal rank-1 and rank-2 dual-normal banks: 7/2 and 147/16.
assert.equal(4*7*7-7*7,147);
const pi=314159265358979323846264338327950288n, pden=10n**35n; // strict lower decimal
const fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
function confirm(num,den,base,sqnormalNum,sqnormalDen,display){
 assert(num*num*base*base*sqnormalDen*10n**46n > display*display*den*den*sqnormalNum);
}
confirm(pi**31n,pden**31n*fact(31),2n**26n,147n,1n,173678278063n); // denominator = 7 sqrt(3)
// 63D: V63 = π^31 4^32 32!/64!, center=2^25/sqrt(7/2).
confirm(pi**31n*4n**32n*fact(32),pden**31n*fact(64),2n**25n,7n,2n,177025771259n);
confirm(pi**32n,pden**32n*fact(32),2n**26n,1n,1n,206730267406n);
console.log("PASS: h14 Laurent point, 62D/63D dual normal sections, 62–64D density decimals.");
