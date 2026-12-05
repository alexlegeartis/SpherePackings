'use strict';
const fs=require('fs'),p=require('path');
const [file]=process.argv.splice(2,1);
const {graph}=require(p.join(__dirname,'../P48_ATLAS_TRANSFER_43_44_20261127/verify.js'));
let bwin=0,lwin=0,verts=0,records=0;
const C0=(157/110)**22*5/Math.sqrt(605),L0=1.5**22/18;

const coeff=(H,D,M)=>[BigInt(M)**2n*BigInt(H)**44n,BigInt(D)*(240n*BigInt(D))**44n];
const compare=(A,B)=>A[0]*B[1]-B[0]*A[1];
const C00=[25n*157n**44n,605n*110n**44n];
const L00=[3n**44n,324n*2n**44n];
let best=[0n,1n],bestx=null,bestlat=[0n,1n],besty=null,proof=0;

function clique(A,t){
 const ids=new Map(A.map((_,i)=>[1n<<BigInt(i),i]));
 function go(P,k,list){
   proof++;
   if(k===0)return list;
   let U=P, order=[], colors=[],c=0;
   while(U){
      let Q=U;++c;
      while(Q){let b=Q&(-Q),i=ids.get(b);U^=b;Q&=~(b|A[i]);order.push(i);colors.push(c);}
   }
   for(let j=order.length-1;j>=0;j--){
     if(colors[j]<k)return null;
     const i=order[j],a=go(P&A[i],k-1,[...list,i]);
     if(a)return a;
     P^=1n<<BigInt(i);
   }
   return null;
 }
 return go((1n<<BigInt(A.length))-1n,t,[]);
}
for(const line of fs.readFileSync(file,'utf8').trim().split('\n')){
 const row=line.split(' ').map(Number),[id,D,count]=row;
 if(count!==D)throw Error('class count');
 const Q=new Map;for(let i=3;i<row.length;i+=2)Q.set(row[i],row[i+1]);
 if(Q.size!==D||Q.get(0)!==0)throw Error('bad atlas');
 const v=k=>Array.from({length:4},(_,j)=>Math.floor(k/D**(3-j))%D);
 const mod=x=>(x%D+D)%D, key=a=>a.reduce((s,x)=>s*D+mod(x),0);
 const plus=(a,b)=>a.map((x,j)=>x+b[j]),minus=(a,b)=>a.map((x,j)=>x-b[j]);
 const vals=[...Q].map(([k,h])=>[k,v(k),h]);const top=360*D;
 for (const [k,v,h] of vals)if(h!==Q.get(key(v.map(x=>-x)))||h>top)throw Error('not metric');
 const score=(h,m)=>m*(h/(240*D))**22/Math.sqrt(D);
 function add(H,M,keys,LAT) {
   const b=coeff(H,D,M),val={id,D,H,M,keys,density:score(H,M)};
   if(compare(b,best)>0){best=b;bestx=val;}
   if(LAT&&compare(b,bestlat)>0){bestlat=b;besty=val;}
   if(compare(b,C00)>0){bwin++;console.log('WIN44',val);}
   if(LAT&&compare(b,L00)>0){lwin++;console.log('LATWIN44',val);}
 }
 add(top,1,[0],true);
 const valsort=[...new Set(vals.slice().map(x=>x[2]).filter(x=>x>0))].sort((a,b)=>b-a);
 for(const d of valsort){
   if(compare(coeff(d,D,D),best)<=0 && compare(coeff(d,D,D),bestlat)<=0)continue;
   const sub0=vals.filter(x=>x[2]>=d), bound=sub0.length+1;
   if(compare(coeff(d,D,bound),best)>0){
     let lo=2,hi=bound;
     while(lo<hi){const md=(lo+hi)>>1;if(compare(coeff(d,D,md),best)>0)hi=md;else lo=md+1;}
     const f=(a,b)=>-(Q.get(key(minus(a[1],b[1]))));
     const adj=graph(sub0,f,-d);
     for(let j=lo;j<=bound;j++){
       const t=clique(adj,j-1);
       if(!t)break;
       add(d,j,[0,...t.map(i=>sub0[i][0])],false);
     }
   }
   if(compare(coeff(d,D,bound),bestlat)>0){
     const valid=new Map(),add0=(a,b)=>key(plus(a,b));
     for(const [z,a] of sub0) {
       let k=z,b=a,L=[],yes=true;
       while(k!==0){
         if(Q.get(k)<d){yes=false;break;}
         L.push(b);k=add0(b,a);b=v(k);
         if(L.length>D)throw Error('invalid group');
       }
       if(yes)valid.set(z,L);
     }
     if(compare(coeff(d,D,valid.size+1),bestlat)<=0)continue;
     const keys=[...valid.keys()],seen=new Set();
     function go(T) {
       if(compare(coeff(d,D,T.size),bestlat)>0)add(d,T.size,[...T].sort((x,y)=>x-y),true);
       const id=[...T].sort((a,b)=>a-b).join(',');if(seen.has(id))return;seen.add(id);
       for(const z of keys){
         if(T.has(z))continue;
         const next=new Set(T);let yes=true;
         for(const a of T){
           for (const x of valid.get(z)) {
             const k=add0(v(a),x);
             if(k&&!valid.has(k)){yes=false;break;}
             next.add(k);
           }
           if(!yes)break;
         }
         if(yes)go(next);
       }
     }
     go(new Set([0]));
   }
 }
 records++; verts+=Q.size;
}
console.log(JSON.stringify({records,verts,proof,bwin,lwin,bestx,besty,C0,L0,relative:bestx.density/C0},null,2));

if(records!==640||verts!==392895||bwin||lwin||bestx.D!==405||bestx.H!==137520||bestx.M!==4||besty.D!==405||besty.M!==1)throw Error('unexpected rank-four sweep');
