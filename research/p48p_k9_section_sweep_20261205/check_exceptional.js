'use strict';
const fs=require('fs'),p=require('path');
const [file,Rstr]=process.argv.splice(2,2),R=Number(Rstr);
const assert=require('node:assert/strict');
const {graph,imposs}=require(p.join(__dirname,'../P48_ATLAS_TRANSFER_43_44_20261127/verify.js'));
const row=fs.readFileSync(file,'utf8').trim().split(' '),[id,D,count]=row.slice(0,3).map(Number);
if(count!==D)throw Error('class count');
const Q=new Map;for(let i=3;i<row.length;i+=2)Q.set(BigInt(row[i]),Number(row[i+1]));
if(Q.size!==D||Q.get(0n)!==0)throw Error('bad atlas');
const BD=BigInt(D);
const v=k=>Array.from({length:R},(_,j)=>Number((k/BD**BigInt(R-1-j))%BD));
const mod=x=>(x%D+D)%D, key=a=>a.reduce((s,x)=>s*BD+BigInt(mod(x)),0n);
const minus=(a,b)=>a.map((x,j)=>x-b[j]);
const vals=[...Q].map(([k,h])=>[k,v(k),h]);const top=360*D;
const n=48-R;
assert.equal(D,3**R*({6:3,7:2,8:1}[R]));
const hsort=[...new Set(vals.slice().map(x=>x[2]).filter(x=>x>0))].sort((a,b)=>b-a);
for(const [k,v,h] of vals)if(h!==Q.get(key(v.map(x=>-x)))||h>top)throw Error('not metric');
function larger(m,h) {return BigInt(m)**2n*BigInt(h)**BigInt(n)>BigInt(top)**BigInt(n);}
for(const d of hsort){
 const sub=vals.filter(x=>x[2]>=d);
 let lo=2,hi=sub.length+2;
 while(lo<hi){const md=(lo+hi)>>1;if(larger(md,d))hi=md;else lo=md+1;}
 if(lo>sub.length+1)continue;
 const adj=graph(sub,(a,b)=>-Q.get(key(minus(a[1],b[1]))),-d);
 const t=imposs(adj,lo-1,3000000);
 console.log(R,d,lo,sub.length,t);
 if(t.found)throw Error('WIN');
}

assert.equal(Math.max(...Q.values()),({6:729000,7:1443420,8:2099520})[R]);
