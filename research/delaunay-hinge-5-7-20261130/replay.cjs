// Exact BigInt rational checks. No external dependencies.
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const f=(a,b)=>{
 if(b===undefined){const p=String(a).split('.');return f(BigInt(p.join('')),10n**BigInt(p[1]?.length??0));}
 a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];
};
const plus=([a,b],[c,d])=>f(a*d+b*c,b*d);
const minus=([a,b],[c,d])=>f(a*d-b*c,b*d);
const times=([a,b],[c,d])=>f(a*c,b*d);
const over=([a,b],[c,d])=>f(a*d,b*c);
const pow=([a,b],n)=>f(a**BigInt(n),b**BigInt(n));
const lt=(a,b)=>minus(a,b)[0]<0n;
const chk=(a,b,msg)=>{if(!lt(a,b))throw Error(msg);};
const sum=(...a)=>a.reduce(plus,f(0));
function angleUpper(e,h,h2,base){
 const den=minus(f(2),over(e,f(2)));
 const w=over(pow(e,2),times(f(16),den));
 const upper=sum(f(2,h),over(e,f(2*h)),w);
 const lower=minus(minus(base,over(e,f(h2))),w);
 chk(f(0),lower,'projected squared lengths');
 return over(upper,lower);
}
// h=4, then the h>=5 aggregate (E<=14/15, h^2>=25, and base >=2).
const cos4=angleUpper(f(6,5),4,16,f(5,2));
const cos5plus=angleUpper(f(14,15),5,25,f(2));
chk(cos4,f('.309'),'h=4 upper cosine');
chk(cos5plus,f('.309'),'h>=5 upper cosine');
chk(pow(plus(f(1),times(f(4),f('.309'))),2),f(5),'cos 72');
chk(over(f(6,5),times(f(4),minus(f(2),f(3,5)))),f(1,4),'h=4 norm cancellation');
chk(f(14,3),minus(f(8),f(28,15)),'h>=5 gives hE<=14/3 and 8−2E>=8−28/15');

const n=[5,6,7], threshold=[f(17,10),f(26,15),f(37,21)];
const long=['1.30384','1.31656','1.32736'].map(x=>f(x));
const Z=['1.3','1.2923','1.264912'].map(x=>f(x));
const crop=[f(169,100),f(167,100),f(8,5)];
const upper=[f('.504437299023206166'),f('.400340550250618'),f('.318741391960')];
const prior=['.5044372990232055','.400340550238716','.318741391215996'].map(x=>f(x));
const ceil=['.504437299023126','.400340550228628','.318741391165762'].map(x=>f(x));
const liLower=['.5044372990232061652','.4003405502506178682','.3187413919584357675'].map(x=>f(x));
const norm= q=>minus(pow(q,2),f(1));
const e=[];
for(let i=0;i<3;i++){
 chk(pow(long[i],2),threshold[i],'hinge rounding');
 chk(Z[i],long[i],'nonzero section');
 if(i===0){
  e[i]=times(f(3,16),over(pow(minus(long[i],Z[i]),5),pow(norm(long[i]),2)));
  continue;
 }
 chk(crop[i],pow(Z[i],2),'exterior axial start');
 const s=f(i===1?'.05':'.12');
 const ordinary=f(i===1?'1.3093':'1.322870');
 chk(pow(ordinary,2),f(2*n[i],n[i]+1),'ordinary radius');
 const dl=f(i===1?'.856':'.86'),do0=f(i===1?'.845':'.86');
 chk(pow(dl,2),norm(long[i]),'long sqrt lower');chk(pow(do0,2),norm(ordinary),'ordinary sqrt lower');
 for(const [q,d] of [[long[i],dl],[ordinary,do0]])
   chk(over(minus(q,Z[i]),times(Z[i],d)),over(s,f(2)),'angular separation');
 chk(f(1,n[i]),minus(over(minus(f(1),over(pow(s,2),f(2))),f(2)),s),'at least n+2 tips');
 const upLong=f(i===1?'.86':'.873'),upOrd=f(i===1?'.846':'.775');
 chk(norm(long[i]),pow(upLong,2),'long denominator');
 if(i===1)chk(norm(ordinary),pow(upOrd,2),'ordinary sqrt upper');
 else chk(norm(ordinary),f('.75'),'7D ordinary squared radius');
 const coeff=f(i===1?1:5,i===1?6:32);
 const denO=i===1?pow(upOrd,5):pow(f('.75'),3);
 const denL=i===1?pow(upLong,5):pow(norm(long[i]),3);
 const volume=(q,d)=>times(coeff,over(pow(minus(q,Z[i]),n[i]),d));
 e[i]=plus(volume(long[i],denL),times(f(n[i]+1),volume(ordinary,denO)));
}
chk(f(355,113),f(16,5),'6D k5/k6>1');
const read=([a,b])=>Number(a)/Number(b);
return n.map((d,i)=>{
 const d1=over(upper[i],plus(f(1),times(upper[i],e[i])));
 chk(d1,ceil[i],'strict outward rounding');chk(ceil[i],prior[i],'strictly improves prior');chk(ceil[i],liLower[i],'strictly improves Li');
 return {d,normalizedExterior:read(e[i]),decimal:read(d1),ceiling:read(ceil[i])};
});
})());
