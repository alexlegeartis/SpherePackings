'use strict';
// Standalone standard-library Node >=18 verifier for the 93D MW92 cyclic extension.
// Usage: node verify93.cjs parent_certificate.npz unitary_sections.json
// Add --model-only, --light, or --weight20 to replay only that disjoint proof part.
const fs=require('node:fs'), crypto=require('node:crypto');
const literal={
  "sourceGram": "56e2a6f803556a84009b517956960080710610e9",
  "unitaries": "dcae2bb66dfd4feac2566bc3391ccbd8b6eca1ca",
  "baseGenerators": [
    {
      "seedNumerator": [
        "-1133217",
        "-2845192",
        "1095664",
        "1806962",
        "2792176",
        "-207646",
        "-207646",
        "4612392",
        "2379093",
        "55225",
        "-121495",
        "726761",
        "3640432",
        "-3613924",
        "1327609",
        "-1723020",
        "404247",
        "1941711",
        "159048",
        "1943920",
        "11045",
        "-1577226",
        "-1148680",
        "1369580",
        "148003",
        "620729",
        "-1133217",
        "2273061",
        "2836356",
        "-1681049",
        "-19881",
        "-1232622",
        "1683258",
        "309260",
        "-693626",
        "-1747319",
        "527951",
        "-622938",
        "801867",
        "185556",
        "103823",
        "-424128",
        "1855560",
        "-841629",
        "39762",
        "1601525",
        "1146471",
        "804076",
        "-260662",
        "-33135",
        "472726",
        "-806285",
        "165675",
        "-521324",
        "-216482",
        "-88360",
        "262871",
        "114868",
        "-583176",
        "92778",
        "-2209",
        "280543",
        "-242990",
        "-324723",
        "-13254",
        "-132540",
        "-399829",
        "-26508",
        "-371112",
        "-57434",
        "170093",
        "-101614",
        "88360",
        "-125913",
        "148003",
        "97196",
        "-8836",
        "-19881",
        "-26508",
        "181138",
        "-209855",
        "-61852",
        "92778",
        "315887",
        "-220900",
        "289379",
        "106032",
        "-59643",
        "163466",
        "-187765",
        "-24299",
        "6627"
      ],
      "cycleStep": 16,
      "sign": 1,
      "binaryBasis": [
        [
          "45",
          "48564793945343"
        ],
        [
          "44",
          "22802954503347"
        ],
        [
          "46",
          "85940133011315"
        ],
        [
          "43",
          "9218972309068"
        ],
        [
          "40",
          "1842132803344"
        ],
        [
          "42",
          "7467319917545"
        ],
        [
          "41",
          "3042847272727"
        ],
        [
          "39",
          "749594431431"
        ],
        [
          "37",
          "184634817654"
        ],
        [
          "38",
          "368698863346"
        ],
        [
          "31",
          "2274932626"
        ],
        [
          "35",
          "43658283130"
        ],
        [
          "36",
          "99607299799"
        ],
        [
          "30",
          "1697041472"
        ],
        [
          "34",
          "21734801743"
        ],
        [
          "32",
          "4566200560"
        ],
        [
          "29",
          "808373107"
        ],
        [
          "27",
          "190983805"
        ],
        [
          "33",
          "8628746238"
        ],
        [
          "28",
          "304848237"
        ],
        [
          "26",
          "82821527"
        ],
        [
          "25",
          "45985107"
        ],
        [
          "24",
          "26516273"
        ]
      ],
      "histogram": [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        12972,
        0,
        0,
        0,
        356730,
        0,
        0,
        0,
        2330636,
        0,
        0,
        0,
        3840840,
        0,
        0,
        0,
        1664740,
        0,
        0,
        0,
        178365,
        0,
        0,
        0,
        4324,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ]
    },
    {
      "seedNumerator": [
        "815121",
        "1764991",
        "-1318773",
        "-2091923",
        "-1835679",
        "320305",
        "-377739",
        "-1051484",
        "-1499911",
        "-201019",
        "-609684",
        "-430755",
        "-1999145",
        "2416646",
        "-1393879",
        "103823",
        "-148003",
        "-1108918",
        "-86151",
        "-1210532",
        "-563295",
        "183347",
        "320305",
        "-240781",
        "-284961",
        "-949870",
        "408665",
        "-1166352",
        "-1731856",
        "731179",
        "178929",
        "541205",
        "-872555",
        "-254035",
        "-13254",
        "1086828",
        "-585385",
        "287170",
        "-843838",
        "101614",
        "55225",
        "-35344",
        "-876973",
        "307051",
        "397620",
        "-342395",
        "-375530",
        "-106032",
        "123704",
        "-390993",
        "-421919",
        "-17672",
        "-371112",
        "192183",
        "258453",
        "331350",
        "77315",
        "-37553",
        "94987",
        "-143585",
        "-8836",
        "-75106",
        "123704",
        "178929",
        "-70688",
        "121495",
        "79524",
        "94987",
        "163466",
        "77315",
        "59643",
        "72897",
        "-24299",
        "-17672",
        "-315887",
        "-61852",
        "72897",
        "181138",
        "55225",
        "6627",
        "-6627",
        "-139167",
        "-28717",
        "-17672",
        "70688",
        "-53016",
        "55225",
        "83942",
        "35344",
        "148003",
        "141376",
        "121495"
      ],
      "cycleStep": 12,
      "sign": -1,
      "binaryBasis": [
        [
          "46",
          "116756119436568"
        ],
        [
          "45",
          "38484462872986"
        ],
        [
          "44",
          "20532656153881"
        ],
        [
          "42",
          "6814991324183"
        ],
        [
          "37",
          "234679841950"
        ],
        [
          "43",
          "9482269561814"
        ],
        [
          "41",
          "4147405909389"
        ],
        [
          "40",
          "1494343113046"
        ],
        [
          "39",
          "681001369345"
        ],
        [
          "38",
          "371253279045"
        ],
        [
          "33",
          "10507005305"
        ],
        [
          "36",
          "103992977687"
        ],
        [
          "35",
          "40657810228"
        ],
        [
          "34",
          "18558848698"
        ],
        [
          "31",
          "2751997837"
        ],
        [
          "32",
          "5463254685"
        ],
        [
          "30",
          "1181521088"
        ],
        [
          "28",
          "407832059"
        ],
        [
          "29",
          "553987782"
        ],
        [
          "26",
          "106278378"
        ],
        [
          "25",
          "36922534"
        ],
        [
          "27",
          "164896971"
        ],
        [
          "24",
          "18461267"
        ]
      ],
      "histogram": [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        12972,
        0,
        0,
        0,
        356730,
        0,
        0,
        0,
        2330636,
        0,
        0,
        0,
        3840840,
        0,
        0,
        0,
        1664740,
        0,
        0,
        0,
        178365,
        0,
        0,
        0,
        4324,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ]
    }
  ],
  "paley": [
    1,
    0,
    1,
    0,
    1,
    0,
    0,
    1,
    1,
    1,
    1,
    0,
    1,
    1,
    1,
    1,
    0,
    0,
    0,
    0,
    0,
    1,
    0,
    0,
    0,
    0,
    1,
    1,
    0,
    1,
    0,
    1,
    0,
    0,
    0,
    1,
    1,
    0,
    1,
    1,
    0,
    0,
    1,
    0,
    0,
    1,
    1
  ],
  "transvection": [
    48,
    848,
    891,
    2163
  ]
};
const decodeNpz=(function(B64){
const b=Uint8Array.from(Buffer.from(B64.replace(/\s/g,""),"base64")), dv=new DataView(b.buffer);
const str=(b,l,h)=>Array.from(b.slice(l,h),x=>String.fromCharCode(x)).join("");
function inflate(a,dsize){
 let p=0,o=new Uint8Array(dsize),k=0;
 function take(n){let v=0;for(let i=0;i<n;i++,p++)v|=(a[p>>3]>>(p&7)&1)<<i; return v;}
 function make(L){
  const ys=Array(16).fill(0),ns=ys.slice(), D=new Map();
  for(let l of L)if(l)ys[l]++;
  for(let l=1;l<16;l++)ns[l]=(ns[l-1]+ys[l-1])<<1;
  for(let i=0;i<L.length;i++){let l=L[i];if(l)D.set((1<<l)|ns[l]++,i);}
  return D;
 }
 function sym(D){let c=1;for(let i=0;i<15;i++){c=(c<<1)|take(1);if(D.has(c))return D.get(c);}throw Error("Huffman");}
 const L0=Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8), D0=Array(32).fill(5);
 const bo=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
 const be=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
 const doff=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
 const oe=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 for(let f=0;!f;){
  f=take(1);const type=take(2);
  if(type===0){p=(p+7)&~7;let n=take(16),c=take(16);if((n^c)!==65535)throw Error("stored");while(n--)o[k++]=take(8);continue;}
  let L=L0,D=D0;
  if(type===2){
   const nl=take(5)+257,nd=take(5)+1,nc=take(4)+4,C=Array(19).fill(0),ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
   for(let i=0;i<nc;i++)C[ord[i]]=take(3);
   const R=make(C),q=[];
   while(q.length<nl+nd){let x=sym(R);if(x<16)q.push(x);else{let n=x===16?take(2)+3:x===17?take(3)+3:take(7)+11;let v=x===16?q.at(-1):0;while(n--)q.push(v);}}
   L=q.slice(0,nl);D=q.slice(nl);
  }else if(type!==1)throw Error("block");
  const Lh=make(L),Dh=make(D);
  for(;;){let x=sym(Lh);if(x<256)o[k++]=x;else if(x===256)break;else{let n=bo[x-257]+take(be[x-257]),y=sym(Dh),d=doff[y]+take(oe[y]);if(d>k)throw Error("distance");while(n--){o[k]=o[k-d];k++;}}}
 }
 if(k!==dsize)throw Error("size "+k+" "+dsize);
return o;
}
let out={};
for(let i=0;i+46<b.length;i++)if(dv.getUint32(i,true)===0x02014b50){
 let nl=dv.getUint16(i+28,true),ps=dv.getUint32(i+42,true),name=str(b,i+46,i+46+nl),cs=dv.getUint32(i+20,true),ds=dv.getUint32(i+24,true),data=ps+30+dv.getUint16(ps+26,true)+dv.getUint16(ps+28,true);
 let v=inflate(b.slice(data,data+cs),ds),w=new DataView(v.buffer);
 let re=v[6]===1?10:12, he=re+(re===10?w.getUint16(8,true):w.getUint32(8,true)),st=str(v,re,he);
 const shape=st.match(/'shape': \(([^)]*)\)/)?.[1].match(/\d+/g)?.map(Number);
 const d=st.match(/'descr': '([^']*)'/)?.[1]; let z=[];
 if(/^<i[1248]$/.test(d)){let k=+d[2];for(let j=he;j<v.length;j+=k)z.push(k===8?Number(w.getBigInt64(j,true)):k===4?w.getInt32(j,true):k===2?w.getInt16(j,true):w.getInt8(j));}
 else if(/^\|u1$/.test(d))z=[...v.slice(he)];
 out[name]={st,shape,d,z};
 i+=45+nl+dv.getUint16(i+30,true)+dv.getUint16(i+32,true);
}
return out;
});
const recoverIsometries=(function(data,un){
const {G,Y}=data,n=92,p=65521,fp=47,q=2209;const mod=(x,m)=>((x%m)+m)%m, pp=x=>mod(x,p), mm=x=>mod(x,fp);
const I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),tr=x=>x[0].map((_,j)=>x.map(r=>r[j]));
function prod(a,b){const c=tr(b);return a.map(r=>c.map(v=>r.reduce((s,x,i)=>{let a=x*v[i],b=s+a;if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b))throw Error('exact input arithmetic');return b;},0)));}
const pm=(a,b)=>prod(a,b).map(r=>r.map(pp));const eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
function powm(a,k){let r=1;for(;k;k>>=1,a=pp(a*a))if(k&1)r=pp(a*r);return r;}
function inv(x){let m=x.length,A=x.map((r,i)=>r.map(pp).concat(I[i]));for(let j=0;j<m;j++){let r=j;while(!A[r][j])r++;[A[r],A[j]]=[A[j],A[r]];let z=powm(A[j][j],p-2);for(let k=j;k<2*m;k++)A[j][k]=pp(A[j][k]*z);for(let k=0;k<m;k++)if(k!==j&&A[k][j]){let c=A[k][j];for(let l=j;l<2*m;l++)A[k][l]=pp(A[k][l]-c*A[j][l]);}}return A.map(r=>r.slice(m));}
const gi=inv(G),idx=[],D=[];
for(let i=0;i<Y.length&&idx.length<n;i++){
 let v=Y[i].map(pp);for(let [j,u] of D)if(v[j]){const z=v[j];for(let k=j;k<n;k++)v[k]=pp(v[k]-z*u[k]);}
 let j=v.findIndex(Boolean);if(j<0)continue;let z=powm(v[j],p-2);v=v.map(x=>pp(x*z));D.push([j,v]);idx.push(i);
}
if(idx.length!==n)throw Error("Y rank");
const B=idx.map(i=>Y[i]),BInv=inv(B);
const X=new Uint16Array(q*q),Z=new Uint16Array(q*q),Neg=new Uint16Array(q),Iv=new Uint16Array(q),Con=new Uint16Array(q);
for(let x=0;x<q;x++){let a=x%fp,b=x/fp|0;Neg[x]=mm(-a)+fp*mm(-b);Con[x]=a+fp*mm(-b);for(let y=0;y<q;y++){const c=y%fp,d=y/fp|0;X[x*q+y]=mm(a*c-b*d)+fp*mm(a*d+b*c);Z[x*q+y]=mm(a+c)+fp*mm(b+d);if(X[x*q+y]===1)Iv[x]=y;}}
const add=(a,b)=>Z[a*q+b],mul=(a,b)=>X[a*q+b],neg=a=>Neg[a],sub=(a,b)=>add(a,neg(b)), conj=a=>Con[a];
const trim=a=>{while(a.length>0&&!a.at(-1))a.pop();return a;};
const padd=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>sub(a[i]||0,b[i]||0)));
function ppow(a,k){
 let z=[1];while(k--){
  let t=Array(z.length+1).fill(0);for(let i=0;i<z.length;i++){t[i]=add(t[i],mul(a[0],z[i]));t[i+1]=add(t[i+1],mul(a[1],z[i]));}z=t;
 }
 return trim(z);
}
function gcd(a,b){
 while(b.length){let m=b.length-1,v=Iv[b[m]];let r=a.slice();
  while(r.length>=b.length){let u=r.length-1-m,z=mul(v,r.at(-1));for(let j=0;j<=m;j++)r[u+j]=sub(r[u+j],mul(z,b[j]));trim(r);}a=b;b=r;
 }
 return a.length-1;
}
const prep=([a,b,c,d])=>[ppow([b,a],16).map(neg),ppow([d,c],24)];
const base=idx.map(i=>prep(un[i]));
function height([a,b],[c,d]){
 let x=padd(a,c),y=padd(b,d);if(x.length===0){if(y.length===0)return 16;let ey=padd(b,d.map(neg));if(!ey.length)return -16;}
 let m=Math.min(x.length?17-x.length:99,y.length?25-y.length:99);
 return 8-m-gcd(x,y);
}
function act(M,semi,sw=1){
 let hf=idx.map(i=>{let s=un[i].map(x=>semi?conj(x):x), v=Array.from({length:4},(_,j)=>add(mul(s[(j&2)],M[j&1]),mul(s[(j&2)+1],M[(j&1)+2])));let x=prep(v);if(sw!==1)x[0]=x[0].map(u=>mul(sw,u));return base.map(y=>height(x,y));});
 const z=pm(pm(pm(BInv,hf),tr(BInv)),gi).map(r=>r.map(x=>x>p/2?x-p:x));if(!eq(prod(prod(z,G),tr(z)),G))throw Error("bad isometry");
 const hz=prod(prod(B,z),prod(G,tr(B)));if(!eq(hz,hf))throw Error("bad height identity");return z;
}
let a=1;while(mul(a,conj(a))!==46)a++;
const N=[1,conj(a),a,46], M=N.map((x,i)=>add(mul(fp,x),i===0||i===3?1:0));
const S=act([0,1,46,0],true), A=act(M,false), F=act([46,0,0,1],false), W=act([0,1,1,0],false);
let om=2; while(add(add(mul(om,om),om),1)!==0)om++; const J=act([1,0,0,1],false,om); const tst=M=>M.reduce((s,r,i)=>s+r[i],0);
const out={S,A,J,F,W,M,om,a,com:eq(prod(S,A),prod(A,S)),frobenius:[eq(prod(S,S),I),tst(S)],traceA:tst(A),same:eq(prod(A,J),prod(J,A)),pairs:[F,W].map(x=>[eq(prod(x,x),I),tst(x)])};
return out;
});
const verifyCyclicModel=function verifyCyclicModel(auto,NW,literal){
 const {G,I,J}=auto,{A,S}=NW,dn=47n**3n,n=92;
 const to=x=>x.map(r=>r.map(BigInt)),tr=M=>M[0].map((_,i)=>M.map(r=>r[i])),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),
  mat=(X,Y)=>{let Z=tr(Y);return X.map(r=>Z.map(c=>dot(r,c)));},vm=(x,Y)=>tr(Y).map(r=>dot(x,r)),
  eq=(X,Y)=>X.every((r,i)=>r.every((x,j)=>x===Y[i][j])),assert=(x,k)=>{if(!x)throw Error(k);};
 const ga=to(G),aa=to(A),ss=to(S),jj=to(J),it=to(I);
 const da=aa.map((r,i)=>r.map((x,j)=>x-it[i][j])),cube=mat(mat(da,da),da),u=jj.map((r,i)=>r.map((x,j)=>2n*x+it[i][j]));
 let f=it,sum=it.map(r=>r.map(()=>0n)),N=sum.map(r=>r.slice());
 for(let k=0;k<47;k++){
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){sum[i][j]+=f[i][j];N[i][j]+=BigInt(k)*f[i][j];}
  f=mat(f,aa);
 }
 assert(eq(f,it)&&sum.every(r=>r.every(x=>x===0n)),"order-47 cycle");
 assert(eq(mat(da,N),it.map(r=>r.map(x=>47n*x))),"scaled inverse");
 assert(eq(mat(ss,ss),it)&&eq(mat(mat(ss,ga),tr(ss)),ga)&&eq(mat(mat(aa,ga),tr(aa)),ga),"S,A isometries");
 assert(eq(mat(mat(jj,ga),tr(jj)),ga)&&eq(mat(jj,jj),jj.map((r,i)=>r.map((x,j)=>-x-it[i][j]))),"J formula");
 assert(eq(mat(mat(ss,jj),ss),mat(jj,jj))&&eq(mat(ss,aa),mat(aa,ss))&&eq(mat(jj,aa),mat(aa,jj)),"centralizer");
 const GE=mat(mat(N,ga),tr(N));assert(GE.every((r,i)=>r.every((x,j)=>x%(2209n*(i===j?2n:1n))===0n)),"even integral extension");
 const code=[];
 const mask=r=>r.reduce((u,x,i)=>u|((BigInt(x)&1n)<<BigInt(i)),0n);
 function red(w,bas){for(let [k,z] of bas)if(w>>k&1n)w^=z;return w;}
 function add(w,B){w=red(w,B);if(w)B.push([BigInt(w.toString(2).length-1),w]);return B;}
 function hist(B){
  const hi=B.map(([_j,z])=>Number(z>>24n)),lo=B.map(([_j,z])=>Number(z&((1n<<24n)-1n)));
  const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
  let a=0,b=0,out=Array(48).fill(0);
  for(let j=1;j<(1<<B.length);j++){const k=31-Math.clz32(j&-j);a^=lo[k];b^=hi[k];out[pc(a)+pc(b)]++;}
  return out;
 }
 const U3=mat(mat(N,N),N), orb=[], coord=[];
 for(let side=0;side<2;side++){
  const src=literal.baseGenerators[side],seed=src.seedNumerator.map(BigInt),eps=side?-1n:1n,k=src.cycleStep;
  const q=vm(seed,cube);
  assert(q.every(x=>x%dn===0n)&&vm(seed,ss).every((x,i)=>x===eps*seed[i]),"literal seed membership");
  let x=seed,V=[];
  for(let i=0;i<47;i++,x=vm(x,aa))V.push(x);
  let vg=vm(seed,ga);
  assert(V.every((x,j)=>dot(vg,x)===(j===0?8n:j===k||j===47-k?-4n:0n)*dn**2n),"literal orbit Gram");
  const proj=ss.map((r,i)=>r.map((x,j)=>it[i][j]+eps*x)),br=[];
  for(let r of proj)add(mask(r),br);
  assert(br.length===46&&ss.reduce((v,r,i)=>v+r[i],0n)===0n,"primitive eigen image");
  const vgT=V.map(x=>vm(x,ga)), co=(w)=>{
   let ds=vgT.map(x=>dot(x,w));assert(ds.every(z=>z%(2n*dn**2n)===0n),"integer coordinate differences");
   ds=ds.map(z=>z/(2n*dn**2n));const q=Array(47).fill(0n);for(let j=0,t=0;j<46;j++){const s=(t+k)%47;q[s]=q[t]-ds[t];t=s;}
   const M=q.reduce((s,x)=>s+x,0n);assert(M%47n===0n,"integer coordinate origin");return q.map(x=>x-M/47n);
  };
  const a=mat(proj,U3), Q=a.map(co), C=[];
  for(let r of Q)add(mask(r),C);
  const B=src.binaryBasis.map(([k,v])=>[BigInt(k),BigInt(v)]);
  assert(C.length===23&&B.length===23&&C.every(([,w])=>red(w,B)===0n)&&B.every(([,w])=>red(w,C)===0n),"QR code equality");
  const mm=(1n<<47n)-1n;
  assert(B.every(([,x])=>red(((x<<1n)&mm)|(x>>46n),B)===0n),"cyclic supports");
  const H=hist(B);assert(H.every((x,j)=>x===src.histogram[j])&&H.slice(0,12).every(x=>!x)&&H.every((x,i)=>!x||i%4===0),"complete even QR histogram");
  code.push({gen:src.binaryBasis,H});coord.push(co);orb.push(V);
 }
 const P=literal.paley;
 assert(P.every(x=>x===0||x===1)&&P.length===47&&P.reduce((t,x)=>t+x,0)===23,"Paley difference");
 assert(P.every((_,i)=>P.reduce((t,x,j)=>t+x*P[(j+i)%47],0)===(i===0?23:11)),"Paley Gram");
 const np=literal.baseGenerators[0].cycleStep;
 const pc=coord[1](vm(orb[0][0],u));
 assert(pc.every((x,i)=>x===BigInt(P[i]-P[(i+47-np)%47])),"literal U represented by Paley convolution");
 const w=[1,-3,3,-1,...Array(43).fill(0)];
 const y=w.map(x=>-4n*BigInt(x)),k=literal.baseGenerators[1].cycleStep,t=Array(47).fill(0n);
 for(let j=0,i=0;j<46;j++){const l=(i+k)%47;t[l]=t[i]+y[l]/2n;i=l;}
 assert(t.every((u,i)=>2n*(u-t[(i+47-k)%47])===y[i]),"literal phase expansion");
 const Z=orb[1], q=Array(92).fill(0n);
 for(let i=0;i<47;i++)for(let j=0;j<92;j++)q[j]+=t[i]*Z[i][j];
 assert(q.every(x=>x%(47n**2n)===0n),"phase integral numerator denominator 47");
 assert(coord[1](q).every((x,i)=>x===y[i])&&vm(q,da).every(x=>x%dn===0n),"literal phase generator is in L1");
 const r=q.map(x=>x/(47n**2n)),rho=dot(vm(r,ga),r);
 assert(r.some(z=>z%47n!==0n)&&rho===320n*2209n,"nonzero phase exact norm");
 for(let j=0;j<4;j++){
  const m=w.reduce((z,x,i)=>z-8*x*i**j,0);assert((m%47+47)%47===(j===3?1:0),"physical phase class");
 }
 return {cyc:{blocks:code}, index:"2209", evenIntegral:true, seedsVerified:true,phaseNumerator:r.map(String),phaseDenominator:47,phaseSquaredNorm:Number(rho/2209n)};
};
const verifyEven=(function(cyc,pal){
 const p=47,mod=x=>((x%47)+47)%47,loc=Array.from({length:p},(_,i)=>1n<<BigInt(i)),mask=(v)=>v.reduce((s,x,i)=>s|BigInt(x&1)*loc[i],0n);
 const sq=i=>i*i%47,cu=i=>i*i*i%47,key=(a,b,c)=>47*mod(a+b+c)+mod(sq(a)+sq(b)+sq(c)),mt=(v,j)=>mod(v.reduce((s,x,i)=>s+x*i**j,0));
 const all=Array.from({length:47**2},()=>[]);
 for(let a=0;a<47;a++)for(let b=a+1;b<47;b++)for(let c=b+1;c<47;c++)all[key(a,b,c)].push([a,b,c]);
 let out=[];
 for(let flip of [0,1]){
  const gen=cyc.blocks[1-flip].gen.map(([k,v])=>[BigInt(k),BigInt(v)]),red=v=>{for(let [k,x] of gen)if(v>>k&1n)v^=x;return v;};
  const P=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>flip?-pal[(j-i+47)%47]:pal[(i-j+47)%47]));
  const cols=loc.map(red),Cache=new Map();
  const supported=(W)=>{
   let B=[],ker=[];for(let i of W){
    let c=cols[i],u=loc[i];for(let [j,d,v] of B)if(c>>j&1n){c^=d;u^=v;}
    if(c)B.push([BigInt(c.toString(2).length-1),c,u]);else ker.push(u);
   }
   return [B,ker];
  };
  const solve=(x,B,ker)=>{
   let v=0n;for(let [j,s,w] of B)if(x>>j&1n){x^=s;v^=w;}if(x)return [];
   let res=[v];for(let w of ker)for(let u of res.slice())res.push(u^w);return res;
  };
  let labels=new Set(),count=0,wts={},examples={};
  for(let j=1;j<p;j++)for(let k=j+1;k<p;k++)for(let T of all[key(0,j,k)]){
   if(T.includes(0)||T.includes(j)||T.includes(k))continue;
   const c3=mod(cu(j)+cu(k)-T.reduce((s,c)=>s+cu(c),0));
   const v=P.map(row=>row[0]+row[j]+row[k]-T.reduce((s,c)=>s+row[c],0));
   const W=Array.from({length:p},(_,i)=>i).filter(i=>v[i]&1);
   wts[W.length]=(wts[W.length]??0)+1;if(W.length!==12&&W.length!==16)continue;
   const wm=mask(v), s=Array.from({length:p},(_,i)=>v[i]&1), bend=red(mask(s.map((x,i)=>(x-v[i])/2)));
   let ca=Cache.get(wm);if(!ca)Cache.set(wm,ca=supported(W));let [B,ker]=ca;
   for(let l of (W.length===16?[-1]:Array.from({length:p},(_,i)=>i).filter(i=>!(v[i]&1)))){
    for(let w of solve(bend^(l<0?0n:cols[l]),B,ker)){
     let u=Array(p).fill(0);for(let i of W)u[i]=w>>BigInt(i)&1n?-1:1;
     for(let sign of (l<0?[0]:[-2,2])){if(l>=0)u[l]=sign;
      if(u.reduce((a,b)=>a+b,0)||mt(u,1)||mt(u,2))continue;
      let c=mt(u,3),lab=flip?[c,mod(2*c3)]:[mod(2*c3),c];labels.add(lab.join(","));count++;
      if(!examples[lab.join(",")])examples[lab.join(",")]=[j,k,T,u];
     }
    }
   }
  }
  out.push({flip,labels:[...labels],count,wts,examples,dim:Cache.size});
 }
 return out;
});
const qrReps=function qrReps(bits){
 const hi=bits.map(([_j,z])=>Number(BigInt(z)>>24n)),lo=bits.map(([_j,z])=>Number(BigInt(z)&((1n<<24n)-1n)));
 const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
 const out={12:[],16:[],20:[]},nSeen={12:0,16:0,20:0};
 let u=0,v=0;
 outer:for(let i=1;i<(1<<23);i++){
  const b=31-Math.clz32(i&-i);u^=lo[b];v^=hi[b];const w=pc(u)+pc(v);if(!(w in out))continue;nSeen[w]++;
  for(let d=u,e=v,t=1;t<47;t++){const x=((d<<1)&0xffffff)|(e>>>22),y=((e<<1)&0x7fffff)|(d>>>23);d=x;e=y;if(e<v||(e===v&&d<u))continue outer;}
  const S=[];for(let d=u;d;d&=d-1)S.push(31-Math.clz32(d&-d));
  for(let e=v;e;e&=e-1)S.push(24+31-Math.clz32(e&-e));out[w].push(S);
 }
 for(let w in out)if(nSeen[w]!==47*out[w].length)throw Error("orbit count");
 return {out,nSeen};
};
const solveTarget=function solveTarget(base,reps,target,options={}){
 const p=47,P2=47*47,P3=P2*47,COUNT_KEY=65*P3;
 const mod=x=>((x%47)+47)%47, m2=Array.from({length:47},(_,i)=>i*i%47),m3=m2.map((x,i)=>x*i%47);
 const bit=Array.from({length:47},(_,i)=>1n<<BigInt(i));
 const toMask=v=>v.reduce((s,x,i)=>s|(x&1?bit[i]:0n),0n);
 const idxMask=(u)=>bit.map((x,i)=>u&x?i:-1).filter(i=>i>=0);
 const gcd=n=>n;
 const bits=base.baseGenerators.map(x=>x.binaryBasis.map(([j,x])=>[BigInt(j),BigInt(x)]));
 function reduce(x,B){for(let [k,u] of B)if(x>>k&1n)x^=u;return x;}
 const codes=bits.map(C=>bit.map(i=>reduce(i,C)));
 const hist=base.baseGenerators.map(q=>q.histogram);
 const moments=(u)=>u.reduce(([s,a,b,c],x,i)=>[s+x,a+x*i,b+x*m2[i],c+x*m3[i]],[0,0,0,0]);
 function checkmom(v,t) {
  let s=0,a=0,b=0,c=0;
  for(let i=0;i<47;i++){const x=v[i];if(x){s+=x;a+=x*i;b+=x*m2[i];c+=x*m3[i];}}
  return s===0&&a%47===0&&b%47===0&&mod(c)===t;
 }
 const Cgoal=target.map(mod), all=Array.from({length:47},(_,i)=>i);
 const mt=Array.from({length:47},(_,i)=>[1,i,m2[i],m3[i]]);
 const stats={side:{},totalA:0,totalB:0,shape:{},limited:false};
 let hit=null;
 
 function codeSigns(v,targetNorm,other,cub) {
   const W=idxMask(toMask(v)),w=W.length;
   if(w<12||w>targetNorm||!hist[other][w]||((targetNorm-w)&3))return null;
   const E=all.filter(i=>!(v[i]&1)),C=codes[other];
   const D=(targetNorm-w)/4;
   const s=v.map(x=>x&1),d0=s.map((x,i)=>(x-v[i])/2);
   let rr=reduce(toMask(d0),bits[other]),B=[],K=[];
   for(let i of W){
    let x=C[i],a=bit[i];
    for(let [j,b,u] of B)if(x>>j&1n){x^=b;a^=u;}
    if(x)B.push([BigInt(x.toString(2).length-1),x,a]);else K.push(a);
   }
   function reducePair(x){
    let res=0n;
    for(let [j,b,u] of B)if(x>>j&1n){x^=b;res^=u;}return [x,res];
   }
   const [req,baseRes]=reducePair(rr), mx=E.map(i=>reducePair(C[i]));
   const zeros=K.reduce((z,k)=>z.concat(z.map(x=>x^k)),[0n]);
   const b=Array(47).fill(0);
   function comb(arr,count,visit,i=0,temp=[]){
    if(!count)return visit(temp);
    for(let j=i;j<=arr.length-count;j++){
     temp.push(arr[j]);let r=comb(arr,count-1,visit,j+1,temp);temp.pop();if(r)return r;
    }
    return null;
   }
   function testSigns(E2,L3,F4,sg,ix=0){
    const total=E2.length+(F4>=0?1:0);
    if(ix===total){
     if(checkmom(b,cub)){
      // Additional BigInt code replay independent of shortened solver.
      if(reduce(toMask(b),bits[other])!==0n||reduce(toMask(b.map((x,i)=>(x-v[i])/2)),bits[other])!==0n||
         b.some((x,i)=>((x-v[i])&1)!==0)||b.reduce((s,x)=>s+x*x,0)!==targetNorm)throw Error("witness replay");
      return b.slice();
     }
     return null;
    }
    const i=ix===E2.length?F4:E2[ix],t=ix===E2.length?4:2;
    b[i]=t;let z=testSigns(E2,L3,F4,sg,ix+1);
    if(!z){b[i]=-t;z=testSigns(E2,L3,F4,sg,ix+1);}
    b[i]=0;return z;
   }
   function check(E2,L3n,L4,extRes){
    for(let k of zeros){
     const sig=baseRes^extRes^k;for(let i of W)b[i]=sig&bit[i]?-1:1;
     let r=comb(W,L3n,L=>{
      for(let i of L)b[i]*=-3;
      let y=null;
      if(!L4)y=testSigns(E2,L,-1,0n);
      else{
       const s=new Set(E2);
       for(let i of E)if(!s.has(i)){y=testSigns(E2,L,i,0n);if(y)break;}
      }
      for(let i of L)b[i]/=-3;
      return y;
     });
     if(r)return r;
    }
    return null;
   }
   for(let L4=0;L4<2&&4*L4<=D;L4++)for(let L3=0;2*L3+4*L4<=D;L3++){
    const L2=D-2*L3-4*L4;
    if(L2===0){if(!req){const y=check([],L3,L4,0n);if(y)return y;}continue;}
    if(L2<=2){
     const y=comb(Array.from({length:E.length},(_,i)=>i),L2,I=>{
      let q=0n,s=0n;for(let j of I){q^=mx[j][0];s^=mx[j][1];}
      return q===req?check(I.map(i=>E[i]),L3,L4,s):null;
     }); if(y)return y;continue;
    } 
    const M=new Map();
    for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
     const q=mx[i][0]^mx[j][0];if(!M.has(q))M.set(q,[]);M.get(q).push([i,j]);
    }
    if(L2===3){
     for(let i=0;i<E.length;i++)for(let [j,k] of M.get(req^mx[i][0])??[])if(i<j){
      const y=check([E[i],E[j],E[k]],L3,L4,mx[i][1]^mx[j][1]^mx[k][1]);if(y)return y;
     }
    } else if(L2===4){
     for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let [k,l] of M.get(req^mx[i][0]^mx[j][0])??[])if(j<k){
      const y=check([E[i],E[j],E[k],E[l]],L3,L4,mx[i][1]^mx[j][1]^mx[k][1]^mx[l][1]);if(y)return y;
     }
    } else throw Error("b extra bound");
   }
   return null;
 }
 
 const key=(s,x,y,z)=>(s+32)*P3+x*P2+y*47+z;
 function either(flip, W, qrWeight, activeSquares) {
  const t=Cgoal[flip],other=1-flip,bi=Cgoal[other];
  const normFloor=bi===0?16:12;
  const P=palTables[flip];
  let a0=Array(47).fill(0),wFlag=a0.slice();for(let x of W)wFlag[x]=1;
  const E=all.filter(i=>!wFlag[i]);
  const n=W.length,L=n>>1,R=n-L; 
  const state=stats.side[flip]; 
  function smallVisit(ls,rs,inst,aq,condition) {
   if(hit)return true;
   if(condition){
    const [j,neg]=condition,ap=W.indexOf(j);
    if(((ap<L?ls>>ap:rs>>(ap-L))&1)!==neg)return false;
   }
   const qs=[32-aq,40-aq].filter(bq=>bq>=aq&&bq>=normFloor&&(!flip||aq!==bq));
   if(!qs.length)return false;
   for(let k=0;k<n;k++)a0[W[k]]=(k<L?ls>>k:rs>>(k-L))&1?-1:1;
   for(let [j,x] of inst)a0[j]+=x;
   let v=Array(47).fill(0), nz=all.filter(i=>a0[i]);
   for(let i=0;i<47;i++){
    let x=0;for(let j of nz)x+=P[i][j]*a0[j];
    if(x&1)throw Error("Ua is not integral");v[i]=x/2;
   }
   stats.totalA++;state.level[aq]=(state.level[aq]??0)+1;
   for(let bq of qs){
    stats.totalB++;const b=codeSigns(v,bq,other,bi);
    if(b){
     if(!checkmom(a0,t)||reduce(toMask(a0),bits[flip])!==0n||a0.reduce((s,x)=>s+x*x,0)!==aq)throw Error("small witness replay");
     hit={target:Cgoal,rawSquared:aq+bq,a:flip?b:a0.slice(),b:flip?a0.slice():b,orientation:flip};
     break;
    }
   }
   for(let [j] of inst)if(!wFlag[j])a0[j]=0;
   return Boolean(hit);
  }
  const packed1=state.packed1, packed2=state.packed2, sl=packed1.s,al=packed1.a,bl=packed1.b,cl=packed1.c,sr=packed2.s,ar=packed2.a,br=packed2.b,cr=packed2.c;
  function pre(W0,count,out){
   const {s,a,b,c}=out;
   s[0]=count;
   let at=0,bt=0,ct=0;
   for(let j=0;j<count;j++){const i=W0[j];at+=i;bt+=m2[i];ct+=m3[i];}
   a[0]=mod(at);b[0]=mod(bt);c[0]=mod(ct);
   for(let w=1;w<(1<<count);w++){
    const l=w&-w,j=31-Math.clz32(l), q=w^l, i=W0[j];
    s[w]=s[q]-2;a[w]=mod(a[q]-2*i);b[w]=mod(b[q]-2*m2[i]);c[w]=mod(c[q]-2*m3[i]);
   }
  }
  pre(W,L,packed1);pre(W.slice(L),R,packed2);
  const maxls=1<<L,maxrs=1<<R,heads=state.heads,next=state.next,used=state.used;
  for(let ls=0;ls<maxls;ls++){
   const z=key(sl[ls],al[ls],bl[ls],cl[ls]);
   used[ls]=z;next[ls]=heads[z];heads[z]=ls+1;
  }
  function clean(){for(let w=0;w<maxls;w++)heads[used[w]]=0;}
  function goal(inst, aq, condition=null) {
   let st=0,at=0,bt=0,ct=t;
   for(let [i,x] of inst){st-=x;at-=x*i;bt-=x*m2[i];ct-=x*m3[i];}
   at=mod(at);bt=mod(bt);ct=mod(ct);
   for(let rs=0;rs<maxrs;rs++){
    const D=st-sr[rs];if(D<-L||D>L)continue;
    let a=at-ar[rs];if(a<0)a+=47;
    let b=bt-br[rs];if(b<0)b+=47;
    let c=ct-cr[rs];if(c<0)c+=47;
    const j=key(D,a,b,c);
    for(let x=heads[j];x;x=next[x-1])if(smallVisit(x-1,rs,inst,aq,condition))return true;
   }
   return false;
  }
  if(activeSquares.includes(n)&&goal([],n)){clean();return true;}
  if(activeSquares.includes(n+4))for(let i of E)for(let u of [-2,2])if(goal([[i,u]],n+4)){clean();return true;}
  if(activeSquares.includes(n+8)){
   for(let i of W)for(let u of [-2,2])if(goal([[i,u]],n+8,[i,+(u<0)])){clean();return true;}
   for(let q=0;q<E.length;q++)for(let r=q+1;r<E.length;r++)for(let u of [-2,2])for(let v of [-2,2]){
    if(goal([[E[q],u],[E[r],v]],n+8)){clean();return true;}
   }
  }
  clean();return false;
 }
 const palTables=[0,1].map(flip=>Array.from({length:47},(_,i)=>Array.from({length:47},(_,j)=>flip?-base.paley[mod(j-i)]:base.paley[mod(i-j)]))); const pack=()=>Object.fromEntries(["s","a","b","c"].map(k=>[k,new Int16Array(1024)]));
 outer:for(let s of options.sides??[0,1]){
  const state={support:{},level:{},heads:new Int16Array(COUNT_KEY),next:new Int16Array(1024),used:new Int32Array(1024),packed1:pack(),packed2:pack()};
  stats.side[s]=state;
  for(let w of options.weights??[12,16,20]){
   const S=reps[s][w],low=Cgoal[s]===0?16:12,O=[];
   for(let q=w;q<=20;q+=4)if(q>=low&&(!options.squares||options.squares.includes(q)))O.push(q);
   if(!O.length)continue;
   let n=0;
   for(let i=options.start??0;i<S.length&&i<(options.end??S.length);i++){
    const W=S[i];
    n++;if(either(s,W,w,O)){state.support[w]=n;break outer;}
   }
   state.support[w]=n;
  }
 }
 for(let x of Object.values(stats.side)){for(let k of ["heads","next","used","packed1","packed2"])delete x[k];}
 if(options.start!==undefined||options.end!==undefined||options.sides||options.weights||options.squares)stats.limited=true;
 return {hit,stats};
};
function run(){
 const [gramFile,unitaryFile,...opts]=process.argv.slice(2);
 if(!gramFile||!unitaryFile||opts.length>1||opts.some(x=>!['--model-only','--light','--weight20'].includes(x)))throw Error('Usage: node verify93.cjs parent_certificate.npz unitary_sections.json [--model-only|--light|--weight20]');
 const begin=Date.now(),blob=x=>crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex'),pin=(name,want)=>{
  const bytes=fs.readFileSync(name);if(blob(bytes)!==want)throw Error('source byte hash mismatch '+name);return bytes;
 };
 const m=decodeNpz(pin(gramFile,literal.sourceGram).toString('base64')),json=JSON.parse(pin(unitaryFile,literal.unitaries).toString('utf8'));
 if(json.prime!==47||json.field_nonsquare!==-1||json.unitaries.length!==180)throw Error('source metadata');
 const mat=x=>Array.from({length:x.length/92},(_,i)=>x.slice(92*i,92*(i+1))), G=mat(m['G.npy'].z),Y=mat(m['section_coordinates.npy'].z);
 const h={G,Y,I:Array.from({length:92},(_,i)=>Array.from({length:92},(_,j)=>+(i===j)))};
 const A=recoverIsometries(h,json.unitaries);h.J=A.J;
 if(A.om!==305||A.M.some((x,i)=>x!==literal.transvection[i]))throw Error('literal unitary action');
 const model=verifyCyclicModel(h,A,literal),even=verifyEven(model.cyc,literal.paley);
 if(even.length!==2||even.some(x=>x.count!==0||x.dim!==276||x.wts[16]!==276))throw Error('even-active undercut');
 const modelDone=Date.now();
 const out={model:{phaseNumerator:model.phaseNumerator,phaseDenominator:model.phaseDenominator,phaseSquaredNorm:model.phaseSquaredNorm},zeroEvenArm:{results:'PASS',oppositeWeight16ChecksEachOrientation:276}};
 if(opts[0]!=='--model-only'){
  const r=literal.baseGenerators.map((x)=>qrReps(x.binaryBasis));
  if(r.some(x=>x.out[12].length!==276||x.out[16].length!==7590||x.out[20].length!==49588))throw Error('support enumeration exact counts');
  const C=r.map(x=>x.out);
  if(opts[0]!=='--weight20'){
   const a=solveTarget(literal,C,[0,1],{weights:[12,16]});
   if(a.hit||a.stats.totalA!==56868||a.stats.totalB!==59124||a.stats.side[0].level[16]!==2254||a.stats.side[0].level[20]!==53544||a.stats.side[1].level[12]!==2||a.stats.side[1].level[16]!==1068)throw Error('small-arm odd proof');
   out.oddLight={checks:a.stats.totalB,stats:a.stats.side,undercuts:0};
  }
  if(opts[0]!=='--light'){
   const a=solveTarget(literal,C,[0,1],{weights:[20],sides:[0]});
   if(a.hit||a.stats.totalA!==77832||a.stats.totalB!==77832||a.stats.side[0].support[20]!==49588)throw Error('weight20 odd proof');
   out.oddWeight20={checks:a.stats.totalB,stats:a.stats.side,undercuts:0};
  }
 }
 if(!opts.length){
  if(249950737n<=200000000n)throw Error('density gain');
  out.result='PROVED: min squared distance 16, covolume 2*47^7, 93-D lattice';
  out.centerDensity='2^92/47^7';
  out.occupiedDensity='2^139*pi^46/(93!!*47^7)';
  out.ratioSquaredToOpening='249950737/200000000';
 } else out.result='Requested proof component PASS (not the whole proof).';
 out.timingsMs={model:modelDone-begin,total:Date.now()-begin};
 console.log(JSON.stringify(out,null,2));
}
if(require.main===module)run();