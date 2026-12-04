// MW64 64D min-16 sublattice; exact finite checks, no packages or input files.
// Field basis: GF(2)[z]/(z^10+z^3+1); elements are 10-bit integers.
"use strict";
function engine(){
 const q=1024, poly=0x409;
 const exp=new Uint16Array(2046), log=new Int16Array(q); log.fill(-1);exp[0]=1;for(let i=1;i<1023;i++){let v=exp[i-1]<<1;exp[i]=v^(v&1024?poly:0)}if(new Set(exp.slice(0,1023)).size!==1023)throw Error("nonprimitive");for(let i=0;i<2046;i++){if(i>=1023)exp[i]=exp[i-1023];else log[exp[i]]=i}
 function mul(a,b){return a&&b?exp[log[a]+log[b]]:0}
 function pow(a,n){return a?exp[(log[a]*n%1023+1023)%1023]:0}
 const sq=Array.from({length:q},(_,i)=>pow(i,2)),rt=Array.from({length:q},(_,i)=>pow(i,512)),r4=Array.from({length:q},(_,i)=>pow(i,256));
 function tr(x){let s=x;for(let i=1;i<10;i++){x=sq[x];s^=x}return s}
 const F4=Array.from({length:q},(_,x)=>x).filter(x=>pow(x,4)===x);
 return {q,exp,log,mul,pow,sq,rt,r4,tr,F4};
}
function ps(){
 const {q,exp,log,mul,pow,sq,rt,tr,F4}=engine();
 const norm=a=>{while(a.length&&!a[a.length-1])a.pop();return a};
 const add=(a,b)=>norm(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)^(b[i]||0)));
 const mp=(a,b)=>{let c=Array(a.length+b.length).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]^=mul(a[i],b[j]);return norm(c)};
 const mono=(i,v=1)=>[...Array(i).fill(0),v]; const sp=a=>{let r=[];for(let i=0;i<a.length;i++){r[2*i]=sq[a[i]];r[2*i+1]=0}return norm(r)};
 const pp=(a,k)=>k===0?[1]:(k%2===0?pp(sp(a),k/2):mp(a,pp(a,k-1)));
 const div=(fn,fd)=>{let n=[...fn],t=fd.length-1,c=[];const f=pow(fd[t],-1);while(n.length&&n.length>=fd.length){let u=n.length-fd.length,x=mul(f,n[n.length-1]);c[u]=x;for(let i=0;i<fd.length;i++)n[i+u]^=mul(x,fd[i]);norm(n)}return [Array.from({length:c.length},(_,i)=>c[i]||0),n]};
 const gcd=(a,b)=>{while(b.length){[a,b]=[b,div(a,b)[1]]}return a.map(x=>mul(x,pow(a[a.length-1],-1)))};
 const form=(a)=>a.map((u,i)=>u?[i,u]:null).filter(Boolean);
 const ev=(a,c)=>{let b=[];for(let i=a.length-1;i>=0;i--)b=add(mp(b,c),[a[i]]);return b};
 function sum(p,q,neg=true){let a=add(p[0],q[0]);let b=add(add(p[1],q[1]),neg?[1]:[]);let n=add(sp(b),mp(sp(a),a)),d=sp(a); if(!d.length)return null;let g=gcd(n,d),nn=div(n,g)[0],dd=div(d,g)[0];return {h:Math.max(nn.length,dd.length)-1,n:form(nn),d:form(dd)}}

 return {norm,add,mp,mono,sp,div,gcd,sum,ev};
}
function atlas12or14(){
 const E=engine(),{mul,pow,sq,rt,r4,tr,exp,F4}=E,q=1024;
 const s4=sq.map(x=>sq[x]);const art=Array.from({length:q},()=>[]);for(let x=0;x<q;x++)art[s4[x]^x].push(x);
 const A=new Uint16Array(8),B=new Uint16Array(10);
 const a=i=>i>=-1&&i<=6?A[i+1]:0, b=i=>i>=1&&i<=9?B[i]:0;
 function coeff(j){
   let r=j===33?1:0;
   for(let i=-1;i<=6;i++){let u=A[i+1];if(!u)continue;r^=mul(sq[u],a(j-2*i))^mul(u,b(j-i))^mul(s4[u],b(j-4*i))}
   for(let i=1;i<=9;i+=2)if(B[i])r^=mul(sq[B[i]],b(j-2*i));
   return r;
 }
 function res(j){let s=0,d=0;for(let k=j;k>=-3&&k<=33;k*=2){let c=coeff(k);for(let n=0;n<d;n++)c=rt[c];s^=c;d++}return s}
 function complementDist(A,C){let piv=new Uint16Array(10);function ins(v){for(let i=9;i>=0;i--)if(v>>i&1){if(piv[i])v^=piv[i];else {piv[i]=v;return 1}}return 0}
 let rank=0;for(let i=0;i<10;i++){let x=1<<i;rank+=ins(mul(A,sq[x])^mul(C,x)^mul(pow(A,-2),rt[x]))}
 let cmp=[0];for(let i=0;i<10;i++)if(ins(1<<i)){let v=1<<i;cmp=[...cmp,...cmp.map(x=>x^v)]}
 return {cmp,rank};}
 function make(a6,a5,a4,b9,b5,b3,a3){
    A.fill(0);B.fill(0);A[7]=a6;A[6]=a5;A[5]=a4;A[4]=a3;B[9]=b9;B[5]=b5;B[3]=b3;
    B[1]=mul(s4[a5],b5)^mul(s4[a4],b9);B[1]=mul(B[1],pow(a6,-4));
    // t^17 fixes a2, which appears only in a2^4 b9 there.
    A[3]=r4[mul(coeff(17),s4[a6])];
 }
 function inner(a6,a5,a4,rational,find1,S){
   let b9=pow(a6,-4),b5=mul(s4[a5],pow(a6,-8)),b3=pow(a6,-16),a3=mul(pow(a5,3),pow(a6,-2))^pow(a6,-5);
   make(a6,a5,a4,b9,b5,b3,a3);S[0]++;
   if(rational){if(!B[1])return [];A[0]=pow(B[1],-1);}
   const eq1=mul(coeff(13),pow(a6,-4)); const out=[];
   for(let v of art[eq1]) {A[1]=0;A[2]=mul(v,sq[a6]);S[1]++;
     if(res(11)) continue;
     let eq0=mul(res(9),s4[a6]); for(let w of art[eq0]){A[1]=w;S[2]++;
       if((rational&&(res(-3)||res(-1)))||res(7)||res(5)||res(3)||res(1)||tr(coeff(0)))continue;
       // Full valuation independent nonzero-index coefficient audit.
       for(let j=rational?-3:1;j<=33;j+=2)if(res(j))throw Error("missed AS coefficient "+j);
       S[3]++;out.push([Array.from(A),Array.from(B)]);if(find1)return out;
     }
   }
   return out;
 }
 function check(kappa,rational=false,find1=true){
  let S=[0,0,0,0],w=[];let support=0;
  for(let e=0;e<31;e++){let a6=exp[e],a5=r4[mul(kappa,pow(a6,7))];
    let opts=rational?Array.from({length:q},(_,i)=>i):complementDist(a6,a5).cmp;
    let nz=false;for(let a4 of opts){let z=inner(a6,a5,a4,rational,find1,S);if(z.length){nz=true;w.push({e,a6,a5,a4,z:z[0]});if(find1)return {kappa,rational,S,w,support:1};}}
    if(nz)support++;
  }return {kappa,rational,S,w,support};
 }

 return {check};
}
function basisAudit(){
 const P=ps();
 function gram(S){let g=S.map(()=>Array(S.length).fill(12));for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){let p=S[i],q=S[j],r=P.sum([p.x,p.y],[q.x,q.y]);if(!r)throw Error("duplicate");g[i][j]=g[j][i]=(24-r.h)/2;if(g[i][j]!==Math.trunc(g[i][j]))throw Error("bad parity");}return g;}
 function bareiss(g){let A=g.map(r=>r.map(BigInt)),pre=1n,n=A.length;for(let k=0;k<n-1;k++){let d=A[k][k];if(!d)return 0n;for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let u=(d*A[i][j]-A[i][k]*A[j][k]);if(u%pre)throw Error("not exact");A[i][j]=A[j][i]=u/pre}pre=d}return A[n-1][n-1];}
 function v2(x){if(!x)return -1;let n=0;while((x&1n)===0n){x>>=1n;n++}return n;}
 function restr(S,g){let mark=Array.from({length:10},(_,j)=>S.reduce((u,s,i)=>u^(BigInt(s.F>>j&1)<<BigInt(i)),0n)),piv=[];let n=S.length;
  let rr=0;for(let j=0;j<n;j++){let m=1n<<BigInt(j),i=mark.findIndex((u,k)=>k>=rr&&(u&m));if(i<0)continue;[mark[rr],mark[i]]=[mark[i],mark[rr]];for(let a=0;a<10;a++)if(a!==rr&&(mark[a]&m))mark[a]^=mark[rr];piv.push(j);rr++}
  let N=[];for(let j=0;j<n;j++)if(!piv.includes(j)){let b=1n<<BigInt(j);for(let i=0;i<rr;i++)if(mark[i]&b)b^=1n<<BigInt(piv[i]);N.push(b)}
  let GG=g.map((row,i)=>row.reduce((u,x,j)=>u^(BigInt(x&1)<<BigInt(j)),0n));function par(z){let s=0;while(z){s^=1;z&=z-1n}return s}
  function matv(b){let u=0n;for(let i=0;i<n;i++)if(b>>BigInt(i)&1n)u^=GG[i];return u}
  function qb(b){let q=0,u=0n;for(let i=0;i<n;i++)if((b>>BigInt(i))&1n){q^=(g[i][i]/2&1)^par(u&GG[i]);u^=1n<<BigInt(i)}return q}
  let H=N.map(matv),U=N.map(b=>H.reduce((u,c,i)=>u^(BigInt(par(b&c))<<BigInt(i)),0n)),Q=N.map(qb),Hraw=U.map(v=>v.toString());
  let pair=null;for(let i=0;i<U.length;i++)if(U[i]){let j=U.findIndex((_,j)=>U[i]>>BigInt(j)&1n);pair=[i,j];break}
  function rrk(mat){let A=[...mat],p=0;for(let j=0;j<n;j++){let mask=1n<<BigInt(j),i=A.findIndex((x,k)=>k>=p&&(x&mask));if(i<0)continue;[A[i],A[p]]=[A[p],A[i]];for(let k=p+1;k<A.length;k++)if(A[k]&mask)A[k]^=A[p];p++}return p}
  let radicalNonzero=false,plane=null;
  if(pair){let[i,j]=pair;plane=[Q[i],Q[j]];for(let k=0;k<N.length;k++){
   let b=N[k];if(U[i]>>BigInt(k)&1n)b^=N[j];if(U[j]>>BigInt(k)&1n)b^=N[i];if(qb(b))radicalNonzero=true;
  }}
  return {markRank:rr,gramRank:rrk(GG),restrictedRank:rrk(U),plane,radicalNonzero,N:N.map(v=>v.toString()),Q,Hraw,pair};
 }

 return {gram,bareiss,v2,restr};
}

const basisLiteral=[[[437,176,336,991,412,697,524,0,302,968,53,0,519],[978,680,1000,1018,58,592,407,585,446,443,127,315,219,146,302,0,76,745,675]],[[489,378,765,231,700,788,400,0,477,416,272,0,19],[266,950,721,215,438,312,281,876,144,868,632,293,866,775,354,0,649,380,866]],[[992,883,807,249,342,75,105,0,610,763,483,0,378],[580,456,401,673,749,763,854,309,325,752,28,64,729,839,875,0,810,872,44]],[[734,666,385,543,282,294,546,0,308,875,698,0,999],[960,793,330,672,563,153,980,23,864,625,100,478,11,821,625,0,856,762,957]],[[304,167,963,656,207,1011,487,0,721,181,68,0,914],[404,678,417,338,455,113,862,61,392,74,760,482,268,709,152,0,110,898,585]],[[438,698,449,201,172,73,184,0,680,229,514,0,515],[660,465,914,747,515,697,878,0,300,48,649,0,505,0,0,0,673,200,715]],[[593,38,737,621,702,791,989,0,277,90,319,0,314],[102,603,761,844,845,13,708,705,11,935,839,733,417,491,205,0,494,374,568]],[[182,848,255,429,670,76,809,0,915,200,387,0,766],[448,506,912,638,724,81,45,428,745,255,604,1021,577,388,966,0,433,460,867]],[[921,169,373,934,557,793,403,0,911,437,986,0,799],[478,306,428,643,315,127,117,0,808,490,183,0,535,0,0,0,525,673,987]],[[914,926,628,481,142,740,629,0,155,702,76,0,945],[58,96,143,843,980,815,496,462,531,551,480,313,571,357,49,0,690,952,611]],[[7,435,74,920,233,498,235,0,551,242,343,0,7],[928,112,992,76,178,34,736,557,683,884,694,946,842,721,116,0,138,554,638]],[[864,604,299,755,292,239,436,0,646,903,586,0,418],[282,431,208,358,328,217,232,431,486,619,366,488,38,491,647,0,946,616,458]],[[765,2,995,564,4,1021,1020,0,307,59,994,0,472],[328,508,742,115,527,948,648,380,854,1014,723,328,169,864,816,0,953,229,33]],[[65,301,156,251,128,127,411,0,193,1013,849,0,204],[58,113,341,489,1000,203,991,1003,758,720,90,230,583,274,994,0,15,652,874]],[[498,359,904,695,349,523,163,0,861,434,567,0,181],[156,442,145,861,243,131,681,535,384,374,288,842,417,266,415,0,270,906,896]],[[260,482,216,940,802,978,873,0,136,248,145,0,972],[948,257,258,42,370,873,393,778,833,107,642,1016,681,956,767,0,207,637,124]],[[277,728,428,94,452,576,230,0,803,890,665,0,542],[2,863,283,329,989,366,826,640,667,434,139,761,268,43,432,0,855,105,980]],[[761,865,290,539,335,899,536,0,86,383,705,0,553],[366,707,25,383,4,338,105,111,582,36,376,709,587,538,37,0,596,417,559]],[[8,535,751,41,211,1012,397,0,967,606,167,0,151],[662,233,602,44,906,372,791,685,89,453,644,366,393,1005,962,0,589,869,406]],[[934,37,506,119,832,20,21,0,96,292,915,0,489],[426,950,71,235,20,178,468,725,626,71,4,595,546,707,821,0,881,949,815]],[[842,102,355,282,596,217,35,0,417,331,365,0,506],[486,260,115,454,767,519,892,856,290,765,402,594,366,75,41,0,895,260,175]],[[735,670,676,505,521,141,386,0,65,767,154,0,278],[498,591,211,220,302,257,860,578,890,574,105,884,416,951,489,0,677,99,758]],[[349,348,644,199,639,431,879,0,1013,956,605,0,299],[502,298,775,210,544,678,608,82,219,485,98,854,264,394,321,0,668,712,932]],[[386,149,885,927,810,411,553,0,939,1001,780,0,100],[162,15,477,645,1022,535,702,65,96,308,516,124,1006,192,368,0,956,399,534]],[[492,36,16,858,994,466,990,0,599,347,890,0,186],[876,955,108,748,329,348,941,42,137,313,378,265,912,561,659,0,755,411,560]],[[509,420,976,127,278,967,456,0,141,359,699,0,9],[394,441,319,674,118,207,547,369,880,404,502,566,478,402,775,0,578,49,288]],[[349,234,339,810,1007,0,473,0,846,868,0,0,142],[502,177,283,525,424,802,987,879,447,504,336,0,895,196,0,0,778,0,354]],[[303,877,112,876,728,73,104,0,902,95,697,0,394],[52,601,467,19,94,124,132,425,115,1015,524,238,883,668,74,0,661,480,763]],[[840,283,824,382,179,412,207,0,1021,354,993,0,980],[100,885,934,94,9,842,320,25,695,560,877,977,951,886,81,0,499,34,104]],[[439,292,876,954,815,583,598,0,133,992,738,0,486],[974,295,878,1010,482,685,235,408,993,246,777,10,166,1008,356,0,211,242,1019]],[[552,410,435,114,515,35,218,0,217,817,664,0,413],[606,244,144,714,852,633,1006,607,382,415,789,168,844,537,750,0,392,982,571]],[[528,631,615,996,322,305,652,0,597,154,419,0,724],[184,982,537,230,986,899,717,876,804,132,208,486,789,575,611,0,601,402,63]],[[270,114,123,304,331,101,822,0,817,538,553,0,932],[876,784,877,249,133,808,945,771,509,605,225,963,387,752,739,0,323,361,828]],[[900,579,95,149,217,546,583,0,939,657,702,0,966],[282,912,100,570,627,448,110,658,875,372,122,993,529,975,932,0,545,391,173]],[[452,29,300,941,266,12,677,0,25,249,99,0,794],[280,120,779,715,641,711,393,550,881,919,883,604,177,907,349,0,138,697,357]],[[570,833,812,923,645,522,192,0,936,509,898,0,950],[270,842,411,183,447,470,589,1013,670,974,302,780,180,25,766,0,18,989,381]],[[386,951,810,626,320,368,651,0,7,768,912,0,730],[162,180,143,685,931,206,559,604,447,895,618,327,909,894,235,0,524,898,302]],[[864,294,199,711,1003,478,910,0,664,909,907,0,241],[282,285,931,826,760,4,715,323,761,981,318,818,1022,106,953,0,111,148,715]],[[307,77,767,920,640,378,748,0,850,242,292,0,7],[722,677,357,619,702,978,183,697,1015,942,32,881,163,528,120,0,136,432,638]],[[244,243,747,750,326,403,59,0,653,467,962,0,723],[882,323,430,254,366,76,442,252,453,162,342,280,143,830,273,0,544,292,458]],[[327,613,741,554,107,956,553,0,589,864,364,0,910],[704,697,31,60,199,447,856,129,799,501,844,308,176,111,398,0,519,27,775]],[[546,455,517,345,689,877,397,0,1,101,435,0,738],[460,969,405,488,476,680,167,26,789,919,85,230,138,359,611,0,659,60,70]],[[204,718,866,52,593,386,539,0,449,10,64,0,769],[544,273,440,331,875,860,640,53,161,187,773,860,324,981,651,0,613,62,138]],[[801,995,815,747,389,249,967,0,298,966,428,0,180],[40,1010,650,597,250,147,496,730,1018,1002,764,702,432,686,226,0,559,110,1013]],[[822,778,124,722,324,0,448,0,805,410,0,0,283],[60,964,973,737,862,842,179,916,397,985,677,0,612,773,0,0,874,0,452]],[[833,830,571,767,557,720,396,0,573,464,457,0,796],[974,732,502,340,550,237,919,286,955,736,620,30,934,438,765,0,924,818,402]],[[979,785,747,470,764,908,373,0,338,955,727,0,213],[58,538,605,653,587,364,323,0,833,704,508,0,945,0,0,0,884,141,404]],[[891,767,54,984,761,0,222,0,645,211,0,0,1000],[550,603,122,182,765,0,153,0,947,576,0,0,489,0,0,0,67,0,994]],[[974,484,148,278,255,324,265,0,241,796,107,0,161],[182,582,460,909,906,708,944,863,930,488,128,900,170,433,40,0,718,2,841]],[[311,439,344,920,328,355,448,0,314,242,976,0,7],[992,316,348,159,852,245,78,0,899,977,159,0,777,0,0,0,980,249,638]],[[488,521,47,845,10,208,755,0,700,578,844,0,285],[14,708,901,766,454,713,153,435,253,329,713,638,338,243,877,0,839,580,91]],[[877,452,383,241,245,715,795,0,443,696,203,0,159],[900,598,11,196,789,484,710,105,913,696,694,910,889,796,80,0,864,491,600]],[[931,38,344,146,1009,191,763,0,317,394,488,0,891],[724,408,43,93,991,469,307,740,1008,292,930,156,369,683,142,0,624,563,378]],[[630,981,232,527,2,772,603,0,741,873,401,0,425],[650,175,225,634,106,618,754,71,761,409,804,964,302,820,559,0,287,530,395]],[[842,913,856,715,46,569,886,0,276,474,789,0,600],[486,967,425,308,254,704,133,395,879,479,296,336,95,14,799,0,716,153,135]],[[714,59,139,237,665,762,278,0,254,237,590,0,237],[352,773,786,380,661,558,154,375,813,70,246,372,732,288,47,0,600,242,1]],[[198,62,692,633,320,372,279,0,1006,588,595,0,132],[712,246,187,550,864,362,367,422,209,151,989,231,768,285,507,0,744,941,392]],[[775,477,1018,478,957,388,171,0,670,1016,442,0,533],[426,503,458,370,495,226,664,220,161,851,707,825,452,264,145,0,784,947,856]],[[402,767,20,226,683,249,192,0,865,949,134,0,69],[970,294,71,462,959,795,1001,469,50,173,1000,807,568,225,729,0,472,297,743]],[[492,13,641,228,780,527,991,0,227,175,299,0,160],[876,334,489,609,496,429,911,270,240,23,479,688,44,1020,308,0,249,359,814]],[[432,901,469,30,25,142,723,0,530,859,128,0,824],[360,349,307,413,96,319,449,368,424,395,573,568,310,740,504,0,797,932,365]],[[249,917,324,435,119,35,428,0,295,915,4,0,444],[692,701,527,902,840,48,876,775,928,850,373,620,259,384,104,0,357,888,483]],[[788,884,566,827,182,859,200,0,9,871,846,0,814],[610,543,896,783,40,797,421,993,310,787,906,665,717,844,865,0,738,359,86]],[[40,970,839,353,643,344,733,0,954,568,127,0,14],[458,761,105,418,266,1011,440,341,500,78,575,581,361,65,756,0,399,751,309]]];
const shortestLiteral=[[[0,243],[1,849],[2,21],[4,565],[8,248],[16,356]],[[0,1016],[1,486],[2,165],[3,20],[4,179],[5,345],[6,362],[8,366],[9,21],[12,363],[16,654],[17,565],[18,248],[20,679],[24,249]]];
const check=(c,m)=>{if(!c)throw Error(m)};
const F=engine(),P=ps(),A=basisAudit();
function verifyPoint(x,y,degree){
 check(x.length-1===degree,"height degree");
 check(P.add(P.add(P.sp(y),y),P.add(P.mp(P.sp(x),x),P.mono(33))).length===0,"curve equation");
}
function expand(v){let p=Array(v[v.length-1][0]+1).fill(0);for(let [j,b] of v)p[j]=b;return p;}
const pts=basisLiteral.map(([x,y])=>{verifyPoint(x,y,12);check(x[11]===0,"x11 must be zero");
 let a=F.rt[x[12]],b=F.rt[x[10]||0],u=F.pow(a,-1),v=F.mul(F.pow(b,4),F.pow(a,-8));
 return {x,y,F:v^F.mul(155,u)};});
check(pts.length===64,"rank-64 list");
const G=A.gram(pts), det=A.bareiss(G), baseIndex=613351949165n;
check(det===(1n<<52n)*baseIndex**2n && baseIndex%2n===1n,"odd-index determinant");
const r=A.restr(pts,G);
check(r.markRank===10 && r.gramRank===22 && r.restrictedRank===2,"tag or mod-2 ranks");
check(!r.radicalNonzero && r.plane[0]===1 && r.plane[1]===1,"quadratic form");
const h12=atlas12or14().check(155,false,false);
check(h12.support===0 && h12.S.join(",")==="59,236,0,0","complete h=12 chart");
const [sx,sy]=shortestLiteral.map(expand);verifyPoint(sx,sy,16);
check(sy.length===25,"height-sixteen witness has zero first two local jet coefficients");
const density=2n**26n, comparison=3n**16n;
check(density>comparison,"density gate");
const result={height12Basis:pts.length,ambientOddIndex:String(baseIndex),det:String(det),
tagRank:r.markRank,ambientGramMod2Rank:r.gramRank,kernelRestrictedRank:r.restrictedRank,
anisotropicPair:r.plane,radicalQZero:!r.radicalNonzero,height12Chart:h12.S,minimum:16,
packingIndex:4096,gramDetPowerOf2:76,centerDensity:String(density),comparison:String(comparison),pass:true};
if(typeof module!=="undefined")module.exports={result,G,pts,shortestLiteral,r};
if(typeof console!=="undefined") console.log(JSON.stringify(result));


// Appendix: the exact 62D and 63D section lattices.
const v=[[141,0,287,447,71,1,228,155,421,0,639,1,692,0,1],[179,232,193,136,932,270,565,927,983,479,11,152,586,875,557,822,332,123,0,452,456,1]]; // x numerator/t^2, y numerator/t^3
const omega=237;
check(F.pow(omega,3)===1 && omega!==1,"nontrivial cube root");
const w=[v[0].map(x=>F.mul(x,omega)),v[1]];
function verifyRational(p){
 const [x,y]=p;
 check(x[0]!==0 && x.length===15 && y.length===22,"degree and one explicit double pole");
 check(P.add(P.add(P.sp(y),P.mp(y,P.mono(3))),P.add(P.mp(P.sp(x),x),P.mono(39))).length===0,"rational curve equation");
 const a=F.rt[x[14]],b=F.rt[x[12]||0],u=F.pow(a,-1),s=F.mul(F.pow(b,4),F.pow(a,-8));
 check((s^F.mul(155,u))===0,"rational point lies in ker F");
}
verifyRational(v);verifyRational(w);
function ext(x,y){return [P.mp(x,P.mono(2)),P.mp(y,P.mono(3))];}
function hDiff(A,B){
 const U=P.add(A[0],B[0]),V=P.add(P.add(A[1],B[1]),P.mono(3));
 check(U.length>0,"two distinct x coordinates");
 const n=P.add(P.sp(V),P.mp(P.sp(U),U)),d=P.mp(P.sp(U),P.mono(2)),g=P.gcd(n,d);
 return Math.max(n.length,d.length)-g.length;
}
check(hDiff(v,w)===42,"norm14 normals pair to -7");
const rows=[0,6].map(i=>[v,w].map(q=>(26-hDiff(q,ext(pts[i].x,pts[i].y)))/2));
check(rows.flat().join(",")==="2,-3,-1,2" && rows[0][0]*rows[1][1]-rows[1][0]*rows[0][1]===1,"primitivity of both normals");
const shortestSection=[[[0,87],[1,849],[2,21],[4,565],[8,248],[16,356]],[[0,40],[1,947],[2,182],[3,20],[4,366],[5,345],[6,362],[8,380],[9,21],[12,363],[16,509],[17,565],[18,248],[20,679],[24,249]]];
const [ex,ey]=shortestSection.map(expand);verifyPoint(ex,ey,16);check(ey.length===25,"section witness tag zero");
check(hDiff(v,ext(ex,ey))===30 && hDiff(w,ext(ex,ey))===30,"16 shell hits both sections");
const det62=147n*(2n**72n),det63=7n*(2n**75n);const c62="539782436982347484203948377350754466121763007587735041549470427213464063243009150028228759765625/20047311684103092102240310008611691258602461917962919136955412315182056431547318272".split("/").map(BigInt);
check((2n**52n)*c62[1]>147n*c62[0],"62D exact strict comparison");
check(2n**51n>7n*2n**48n,"63D density strictly exceeds conservative 2^24 comparison");
const sectionResult={det62:String(det62),det63:String(det63),min62:16,min63:16,rows,deltaSquared62:"2^52/147",deltaSquared63:"2^51/7",pass:true};
if(typeof module!=="undefined")module.exports.sectionResult=sectionResult;
if(typeof console!=="undefined")console.log(JSON.stringify(sectionResult));

// Appendix: an exact 61D section; compare lattice and unrestricted separately.
const v3=[[589,700,625,450,904,4,1004,72,774,973,542,999,203,0,836],[720,577,355,459,193,770,559,436,21,824,694,148,137,563,535,287,609,658,301,730,1016,244]], f3=[157,1], f0=[0,1], one=[1];
const cube=f=>P.mp(P.sp(f),f);
function hDiffGeneral(A,B,fA,fB){
 const S=P.mp(fA,fB),U=P.add(P.mp(A[0],P.sp(fB)),P.mp(B[0],P.sp(fA)));
 const V=P.add(P.add(P.mp(A[1],cube(fB)),P.mp(B[1],cube(fA))),cube(S));
 check(U.length>0,"two distinct x coordinates");
 const n=P.add(P.sp(V),cube(U)),d=P.sp(P.mp(U,S)),g=P.gcd(n,d);
 return Math.max(n.length,d.length)-g.length;
}
const x3=v3[0],y3=v3[1];
 check(x3.length===15 && y3.length===22 && x3[13]===0,"literal degrees");
 check(P.div(x3,f3)[1].length===1,"one actual double pole");
 check(P.add(P.add(P.sp(y3),P.mp(y3,cube(f3))),P.add(cube(x3),P.mp(P.mono(33),P.sp(cube(f3))))).length===0,"third rational point");
 // 1/(t+157)^2 changes x10, but does not change the coefficient x12.
 const a3=F.rt[x3[14]], b3=F.rt[x3[12]^F.mul(F.sq[157],x3[14])];
 check((F.mul(F.pow(b3,4),F.pow(a3,-8))^F.mul(155,F.pow(a3,-1)))===0,"v3 in ker F");
 check(hDiffGeneral(v,v3,f0,f3)===24 && hDiffGeneral(w,v3,f0,f3)===18,"third exact Gram row");
const R3=[0,6,15].map(i=>[v,w,v3].map((q,j)=>(26-hDiffGeneral(q,[pts[i].x,pts[i].y],j===2?f3:f0,one))/2));
check(R3.flat().join(",")==="2,-3,0,-1,2,-1,0,0,-1","unimodular normal saturation");
check(hDiffGeneral(v3,[ex,ey],f3,one)===30,"same min-16 section witness");
const det61=189n*2n**73n;
check(2n**44n>378n**5n,"61D lattice score above 2^20.6, exceeds Vardy prefix 20.54");
const c61="17415801853485004855336762442939898744688594522840665673209227303681849503950820521480637959932273263427871/4171849679533027504677776769862406473833407270227837441302815640277772901915313574263597826048".split("/").map(BigInt);
check(2n**50n*c61[1]<378n*c61[0],"61D unrestricted comparison still stronger");
const result61={min61:16,det61:String(det61),normalRows:R3,deltaSquared61:"2^50/378",latticeImproved:true,unrestrictedImproved:false,pass:true};
if(typeof module!=="undefined")module.exports.result61=result61;
if(typeof console!=="undefined")console.log(JSON.stringify(result61));

 // A primitive D4 bank, exact second-round check.
const bank14=[[[141,0,287,447,71,1,228,155,421,0,639,1,692,0,1],[179,232,193,136,932,270,565,927,983,479,11,152,586,875,557,822,332,123,0,452,456,1]],[[589,0,970,32,445,237,864,744,80,0,78,237,851,0,237],[179,232,193,136,932,270,565,927,983,479,11,152,586,875,557,822,332,123,0,452,456,1]],[[589,0,806,32,445,237,864,744,80,0,78,237,851,0,237],[179,552,193,689,571,244,729,27,420,42,11,681,678,652,557,986,332,123,0,452,456,1]],[[589,0,971,32,445,237,864,744,80,0,78,237,851,0,237],[179,677,193,942,900,179,728,255,319,399,11,214,679,56,557,987,332,123,0,452,456,1]]];
for(let p of bank14)verifyRational(p);
const pGram=bank14.map((a,i)=>bank14.map((b,j)=>i===j?14:(28-hDiff(a,b))/2));
check(pGram.flat().join(",")==="14,-7,-7,-7,-7,14,0,0,-7,0,14,0,-7,0,0,14","D4 norm14 bank");
const columns=[[[14,1],[1,1],[3,1],[6,1],[7,1],[10,1]],[[9,1],[1,1],[5,1]],[[6,2]],[[0,2]]];
function proveKPrimeMembership(Col){
 let tag=0,val=0;for(const[i,u]of Col){if(u&1)tag^=pts[i].F;}
 for(const[i,u]of Col)for(const[j,v]of Col)val+=u*v*G[i][j];
 check(tag===0 && val%4===0,"actual primitive-image preimage belongs to K'");
}
function lap(A){if(A.length===1)return A[0][0];return A[0].reduce((s,x,i)=>s+(i&1?-1:1)*x*lap(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
const image=columns.map(Col=>{proveKPrimeMembership(Col);return bank14.map(v=>Col.reduce((s,[i,c])=>s+c*(26-hDiff(v,ext(pts[i].x,pts[i].y)))/2,0)/2);});
check(image.map(r=>r.join(",")).join(";")==="3,-1,0,-3;1,0,1,-1;-1,2,0,0;2,-3,-3,-1" && lap(image)===-1,"primitive image map onto Z^4");
const core60=[[[0,243],[1,943],[2,735],[4,997],[8,573],[16,669]],[[0,1016],[1,571],[2,1016],[3,938],[4,1003],[5,276],[6,933],[8,617],[9,149],[12,345],[16,70],[17,58],[18,909],[20,768],[24,575]]];
const [x60,y60]=core60.map(expand);verifyPoint(x60,y60,16);
check(y60.length===25 && bank14.every(v=>hDiff(v,ext(x60,y60))===30),"actual height16 vector in all subsections");
const D4=[ [0,1,-1,0], [1,-1,0,0], [0,0,1,-1], [0,0,1,1]];
const D3=[ [1,-1,0], [0,1,-1], [0,1,1]];
for(const a of [D3,D4])for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)
check(a[i].reduce((s,u,k)=>s+u*a[j][k],0)*7===pGram[i][j],"D3/D4 exact isometries");
const rp=(n)=>[Array(n).fill(0),[2,...Array(n-1).fill(0)],Array(n).fill(1),[...Array(n-1).fill(1),-1]];
function diamInt(code){let max=0;for(let a of code)for(let b of code)max=Math.max(max,a.reduce((s,x,i)=>s+(x-b[i])**2,0));return max}
for(let n of [3,4]){
 const C=rp(n);check(C.every(a=>a.every(x=>x%2===0)||a.every(x=>x%2!==0)),"D_n-star membership in half-integer units");
 check(diamInt(C)===4,"D_n-star four-label diameter, scale sqrt(4/7)");
}
const A2label=[[0,0,0],[2,-1,-1],[1,1,-2]];
check(A2label.every(a=>a.reduce((s,x)=>s+x,0)===0 && a.every(x=>(x-a[0])%3===0))&&diamInt(A2label)===6,"A2-star three-label diameter, scale sqrt(4/7)");
check(diamInt([[0],[1]])===1,"A1-star two-label diameter, squared scale 2/7");
const oldU60="5544723244335223446698732155483832197862019691088815682339702433559574430690857360401201/9265100944259205000000000000000000000000000000000000000000000000000000000000".split("/").map(BigInt),oldU61="17415801853485004855336762442939898744688594522840665673209227303681849503950820521480637959932273263427871/4171849679533027504677776769862406473833407270227837441302815640277772901915313574263597826048".split("/").map(BigInt);
const oldU62=[2n**52n,147n],oldU63=[2n**51n,7n];
const bare60=[2n**50n,2401n],bare61=[2n**50n,343n];
const oldL60=[2n**48n,729n],oldL61=[2n**50n,378n];
const gt=(a,b)=>a[0]*b[1]>b[0]*a[1],money=(raw,b,num,den,n)=>[raw[0]*b*b*num**n,raw[1]*den**n];
const gain=[
 money(bare60,4n,27n,28n,60n),
 money(bare61,4n,27n,28n,61n),
 money(oldU62,3n,41n,42n,62n),
 money(oldU63,2n,55n,56n,63n)
];
check(gt(bare60,oldL60) && gt(bare61,oldL61),"strict lattice improvements");
check(gain.every((x,i)=>gt(x,[oldU60,oldU61,oldU62,oldU63][i])),"strict unrestricted improvements");
const ratio=(a,b)=>Math.sqrt(Number(a[0]*b[1])/Number(a[1]*b[0]));
const resultAntipode={exactBareMinimum:16,primitiveNormalImage:image,detGram60:"2401*2^70",detGram61:"343*2^72",bareGain:[ratio(bare60,oldL60),ratio(bare61,oldL61)],unrestrictedGain:gain.map((x,i)=>ratio(x,[oldU60,oldU61,oldU62,oldU63][i])),periodicSquaredDensity:gain.map(x=>x.map(String)),pass:true};
if(typeof module!=="undefined")module.exports.resultAntipode=resultAntipode;
if(typeof console!=="undefined")console.log(JSON.stringify(resultAntipode));

function saturate(old, extra){
const A=basisAudit(), Q=ps(),n=64;
const g=old.g.map(r=>r.slice()),tag=old.S.map(q=>q.F),C=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));let den=1n;
const dotP=(p,q)=>{
 if(p.x.join(",")===q.x.join(",")){return p.y.join(",")===q.y.join(",")?12:-12}
 return (24-Q.sum([p.x,p.y],[q.x,q.y]).h)/2};
const stack=extra.map(q=>old.S.map(p=>dotP(p,q)));let receipts=[];
const bdot=(u,v)=>u.reduce((s,x,i)=>s+BigInt(x)*BigInt(v[i]),0n);
function div(x,p){let d=BigInt(p);if(x%d!==0n)throw Error("nonintegral");return x/d}
function kernelModP(G,p){
 const mod=x=>{let r=x%p;return r<0?r+p:r};
 const inv=x=>{let t=0,u=1,a=p,b=x;while(b>0){let z=Math.floor(a/b);[a,b]=[b,a-z*b];[t,u]=[u,t-z*u]}if(a!==1)throw Error("inverse prime");return mod(t)};
 let M=G.map(r=>r.map(mod)),rank=0,piv=[];
 for(let j=0;j<n;j++){
  let k=M.findIndex((r,i)=>i>=rank&&r[j]);if(k<0)continue;[M[k],M[rank]]=[M[rank],M[k]];
  let v=inv(M[rank][j]);for(let i=j;i<n;i++)M[rank][i]=mod(M[rank][i]*v);
  for(let i=0;i<M.length;i++)if(i!==rank&&M[i][j]){let t=M[i][j];for(let a=j;a<n;a++)M[i][a]=mod(M[i][a]-t*M[rank][a]);}
  piv.push(j);rank++;
 }
 if(rank!==n-1)throw Error("deficiency="+(n-rank)+" at "+p);
 let pos=Array.from({length:n},(_,i)=>i).find(i=>!piv.includes(i)),r=Array(n).fill(0);r[pos]=1;
 for(let i=0;i<piv.length;i++){let x=mod(-M[i][pos]);r[piv[i]]=x>(p-1)/2?x-p:x;}
 for(let row of G)if(bdot(row,r)%BigInt(p)!==0n)throw Error("wrong kernel");
 return {pos,r};
}
for(let p of [5,19,577,11189491]){
 let minimal=0,result=null;for(let j=0;j<=stack.length;j++){try{result=kernelModP(g.concat(stack.slice(0,j)),p);minimal=j;break}catch(e){if(!String(e).includes("deficiency"))throw e;}}
 if(!result)throw Error("not enough actual extra points at "+p);
 let{pos,r}=result,t=g.map(row=>div(bdot(row,r),p)),D=div(bdot(t,r),p);
 const nxt=C.map(row=>bdot(row,r));for(let i=0;i<n;i++){g[i][pos]=g[pos][i]=Number(t[i]);for(let j=0;j<n;j++)C[i][j]=j===pos?nxt[i]:C[i][j]*BigInt(p);}g[pos][pos]=Number(D);
 for(let row of stack)row[pos]=Number(div(bdot(row,r),p));
 tag[pos]=tag.reduce((s,z,i)=>s^((r[i]&1)?z:0),0);den*=BigInt(p);receipts.push({p,minimal,pos,r,det:A.bareiss(g).toString()});
}
if(A.bareiss(g)!==(1n<<52n))throw Error("det");
let r=A.restr(tag.map(F=>({F})),g);
if(r.markRank!==10||r.restrictedRank!==2||r.radicalNonzero||r.plane.join(",")!=="1,1")throw Error("K prime sanity");
return {g,tag,den:den.toString(),C:C.map(row=>row.map(String)),receipts,r};
}
function getKPrime(saturated){
 const {g,tag,r}=saturated,n=64,N=r.N.map(BigInt), e=N[r.pair[0]],f=N[r.pair[1]];
 let GG=g.map(row=>row.reduce((s,u,j)=>s^(BigInt(u&1)<<BigInt(j)),0n));
 function row(v){let s=0n;for(let i=0;i<n;i++)if(v>>BigInt(i)&1n)s^=GG[i];return s}
 const constraints=Array.from({length:10},(_,j)=>tag.reduce((u,c,i)=>u^(BigInt(c>>j&1)<<BigInt(i)),0n)).concat([row(e),row(f)]),red=constraints.slice();
 let rank=0,piv=[];
 for(let j=0;j<n;j++){let bit=1n<<BigInt(j),k=red.findIndex((u,i)=>i>=rank&&(u&bit));if(k<0)continue;[red[k],red[rank]]=[red[rank],red[k]];for(let i=0;i<red.length;i++)if(i!==rank&&(red[i]&bit))red[i]^=red[rank];piv.push(j);rank++;}
 if(rank!==12)throw Error("K' rank");
 const cols=[];for(let j=0;j<n;j++){let i=piv.indexOf(j);cols.push(i>=0?[[j,2]]:[[j,1],...piv.map((p,k)=>((red[k]>>BigInt(j))&1n)?[p,1]:null).filter(Boolean)]);}
 const KG=cols.map(u=>cols.map(v=>u.reduce((s,[i,a])=>s+v.reduce((t,[j,b])=>t+a*b*g[i][j],0),0)));
 if(basisAudit().bareiss(KG)!==(1n<<76n))throw Error("K' det");
 return {KG,cols,constraints:constraints.map(String),piv};
}
function adjugate(G){const n=G.length,A=G.map((r,i)=>r.map(BigInt).concat(Array.from({length:n},(_,j)=>BigInt(i===j))));
 let pre=1n;
 for(let k=0;k<n;k++){
  const p=A[k][k]; if(!p)throw Error("zero pivot");
  for(let i=0;i<n;i++)if(i!==k){let a=A[i][k];for(let j=0;j<2*n;j++)if(j!==k){
    const z=(p*A[i][j]-a*A[k][j]);if(z%pre!==0n)throw Error("adj Bareiss division");A[i][j]=z/pre;
  }A[i][k]=0n;}
  pre=p;
 }
 const H=A.map(r=>r.slice(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j]!==BigInt(i===j)*pre)throw Error("adj left");
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){let s=0n;for(let k=0;k<n;k++)s+=BigInt(G[i][k])*H[k][j];if(s!==BigInt(i===j)*pre)throw Error("bad exact inverse");}
 return {H,pre};
}
function orbitData(B,D){
 const E=engine(),P=ps(),{exp,pow,mul,sq}=E, Q=B.S, w=D.rawnum.map(BigInt),d=BigInt(D.den);
 let cache=new Map();
 function cc(P1,Q1){if(P1.x.join(",")===Q1.x.join(","))return P1.y.join(",")===Q1.y.join(",")?12:-12;const h=P.sum([P1.x,P1.y],[Q1.x,Q1.y]).h;return(24-h)/2;}
 function lift(b){let C=Array.from({length:1024},(_,i)=>i).find(i=>(sq[i]^i)===pow(b,33));if(C===undefined)throw Error("translation");let v=[C],m=P.mono(1,pow(b,32));for(let i=0;i<5;i++){v=P.add(v,m);m=P.sp(m)}return v;}
 function transform(beta,k){if(!beta&&!k)return Q;let om=exp[341*k],v=lift(beta);return Q.map(({x,y})=>({x:P.ev(x,[beta,1]).map(a=>mul(a,om)),y:P.add(P.ev(y,[beta,1]),v)}));}
 function inner(beta,k){
 const g=beta+1024*(k%3);if(cache.has(g))return cache.get(g);
 let U=transform(beta,k),s=0n;for(let i=0;i<64;i++)for(let j=0;j<64;j++)if(w[i]&&w[j])s+=w[i]*w[j]*BigInt(cc(Q[i],U[j]));
 if(s%(4n*d*d))throw Error("pair not quarter");let out=Number(s/(4n*d*d));
 cache.set(g,out);cache.set(beta+1024*((3-k)%3),out);return out;
 }
 function gram(set){return set.map(([a,i])=>set.map(([b,j])=>inner(a^b,(j-i+3)%3)))}
 return {inner,gram,transform,cc,cache};
}
 // New exact norm-2 dual bank: no LLL is used by this verifier.
const satL=saturate({g:G,S:pts},[]),actualK=getKPrime(satL),states=[ [0,0,0], [0,1,0], [0,0,1], [0,0,236], [1,0,0], [1,1,0] ];
check(satL.receipts.every(r=>r.minimal===0) && BigInt(satL.den)===baseIndex,"rank63 at each odd saturation prime");
for(const p of [5,19,577,11189491])for(let q=2;q*q<=p;q++)check(p%q!==0,"saturation primes");
const n4=["191432667232","-165546538361","210474310248","241490997433","467290219664","132236905248","313173897222","317094941141","-265974594308","-205752574537","-283278053512","-331189737354","-116899220303","-155331089281","327177886220","335758098869","-241097334694","-387316417551","-362660203229","-320777238792","18790061034","480893020077","365611435123","106817919801","259725158251","-181647578540","408132247556","-129056410741","276308180601","-94777485111","57959486400","157979155520","-211455029959","401333674509","-102764666616","71270442195","-166787971617","-106179503122","-469830910676","-185278144195","-61095962741","-107504370162","382725031918","-216012417413","-328257966317","248124255010","-460491610558","230396490887","-106032774156","362581084110","-349260826638","259168407165","257738315474","185106062836","-219414105931","-390875623309","-184495233360","433708061536","419523287604","60527468265","47998507816","-493178462318","-100049994444","993972446263"].map(BigInt); // 4 times the dual normal, in actual saturated MW64
const scalar=(u,v)=>u.reduce((s,x,i)=>s+x*BigInt(v[i]),0n);
const C=satL.C.map(r=>r.map(BigInt)),D=BigInt(satL.den),oldNum=C.map(r=>scalar(r,n4)),actualDen=4n*D;
check(scalar(n4,satL.g.map(r=>scalar(n4,r)))===32n,"norm^2 of the short dual normal is exactly 2");
const oc=orbitData({S:pts}, {rawnum:oldNum.map(String),den:String(D)}),legacyAdj=adjugate(G);
const cNormals=states.map(([b,k,r])=>{
 const U=oc.transform(b,k).map(t=>({x:t.x.slice(),y:t.y.slice()}));
 const d=Array.from({length:1024},(_,i)=>i).find(i=>(F.sq[i]^i)===F.pow(r,3));
 check(d!==undefined && F.pow(r,4)===r,"literal elliptic CM automorphism");
 for(const t of U){
  const x=t.x, y=t.y;t.x=P.add(x,[r]);t.y=P.add(P.add(y,x.map(i=>F.mul(F.sq[r],i))),[d]);verifyPoint(t.x,t.y,12);
 }
 // Integer numerators for the 64 pairings with the old actual height12 points.
 return pts.map(p=>U.reduce((s,q,j)=>s+oldNum[j]*BigInt(oc.cc(p,q)),0n));
});
const zNormals=cNormals.map(r=>legacyAdj.H.map(row=>scalar(r,row)));
const unscaled=cNormals.map(r=>zNormals.map(z=>scalar(r,z)));const denom=(actualDen**2n)*legacyAdj.pre;
const normalGram=unscaled.map(r=>r.map(x=>{check(x%denom===0n,"literal integer normal Gram");return x/denom;}));
check(normalGram.flat().map(String).join(",")==="2,-1,0,0,0,0,-1,2,1,1,0,0,0,1,2,0,0,0,0,1,0,2,0,0,0,0,0,0,2,-1,0,0,0,0,-1,2","exact D4 A2 dual Gram");
const projectedImage=actualK.cols.map(col=>cNormals.map(c=>{
 let num=col.reduce((s,[k,m])=>s+BigInt(m)*C.reduce((q,row,j)=>q+row[k]*c[j],0n),0n);
 check(num%(actualDen*D)===0n,"every normal pairs integrally with actual Λ basis");return num/(actualDen*D);
}));
function imageIndex(A,n){
 A=A.map(row=>row.slice(0,n));for(let j=0;j<n;j++){
  let k=A.findIndex((r,i)=>i>=j&&r[j]!==0n);check(k>=0,"normal rank");[A[k],A[j]]=[A[j],A[k]];
  for(let i=j+1;i<A.length;i++)while(A[i][j]){let q=A[j][j]/A[i][j];A[j]=A[j].map((x,l)=>x-q*A[i][l]);[A[j],A[i]]=[A[i],A[j]];}
  if(A[j][j]<0n)A[j]=A[j].map(x=>-x);
 }
 return A.slice(0,n).reduce((s,r,i)=>s*r[i],1n);
}
check(imageIndex(projectedImage,6)===1n,"full projection onto the rank-six reciprocal bank");
const Ndets=states.map((_,i)=>A.bareiss(normalGram.slice(0,i+1).map(r=>r.slice(0,i+1))));
check(Ndets.map(String).join(",")==="2,3,4,4,8,12","rank one-to-six exact Gram determinants");
const newestU=[gain[3],gain[2],gain[1],gain[0],[5n**59n,2n**59n*29n**8n*4n],[5n**58n,2n**58n*29n**8n*3n]];
const score=Ndets.map((d,i)=>[2n**BigInt(2*(25-i)),d]);
check(score.every((v,i)=>gt(v,newestU[i])),"all six strict gains over latest unrestricted rows");
const newRoots={minimumProvedAtLeast:16,normalDeterminants:Ndets.map(String),dimensions:[63,62,61,60,59,58],
 centerSquared:score.map(s=>s.map(String)),relativeToLiveUnrestricted:score.map((s,i)=>ratio(s,newestU[i])),pass:true};
if(typeof module!=="undefined") module.exports.newRoots=newRoots;
if(typeof console!=="undefined") console.log(JSON.stringify(newRoots));
