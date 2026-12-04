"use strict";
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto"),vm=require("node:vm");
const checked=(fn,pin,append)=>{
 const buf=fs.readFileSync(path.join(__dirname,fn));
 const got=crypto.createHash("sha1").update("blob "+buf.length+"\0").update(buf).digest("hex");
 if(got!==pin)throw Error("source blob mismatch for "+fn+" "+got);
 const module={exports:{}};vm.runInNewContext(buf.toString("utf8")+append,{module,console:{log(){}}},{filename:fn});
 return module.exports;
};
const dual=checked("verify_dual_norm2_coupled.cjs","d2d049753146bdbe125e6f59b57da4e36dc5c785","\nmodule.exports.tilt={\n  N:uGram.slice(0,2).map(row=>row.slice(0,2).map(q=>q*4)),\n  H:mainRoot.slice(0,2).map(R=>[v,w].map(C=>hDiff(C,ext(...R)))),\n  P:mainRoot.slice(0,2).map(R=>[v,w].map(C=>(46-hDiff(C,ext(...R)))/4)),tag:[v,w],\n};");
const layers=checked("verify_layers_65_66.cjs","faa3bbeb82b63ab8ea7bedc9404ea56ae0ba5b77","\nmodule.exports.tilt={tag:[v,w],fine:hDiff(v,w)};");

function main(dual, layers){
const check=(c,m)=>{if(!c)throw Error(m)};
check(dual.result.pass && dual.result.minimum===16 && dual.result.gramDetPowerOf2===76 && dual.result.kernelRestrictedRank===2 && dual.result.radicalQZero,"published Lambda determinant/minimum and parity quotient");
check(layers.layers.pass && layers.layers.delta66lattice==="2^27/sqrt(3)" && layers.layers.delta66periodic==="2^28/sqrt(7)","pinned distinct prior rows");
const {N,P,H,tag}=dual.tilt;
check(JSON.stringify(tag)===JSON.stringify(layers.tilt.tag) && layers.tilt.fine===42,"common literal tags v,w");
check(N[0][0]===8 && N[1][1]===8 && N[0][1]===-4 && N[1][0]===-4,"tilt norm-two dual A2 Gram times four");
check(H.flat().join(",")==="54,42,42,54" && P.flat().join(",")==="-2,1,1,-2","mixed heights and twice pairings");
const q=(i,j)=>2*(i*i-i*j+j*j), counts={};
for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
  const Q=q(i,j);if(Q>=9||!Q)continue;counts[Q]=(counts[Q]||0)+1;
  if(Q===8)check(i%2===0 && j%2===0,"even layer at Q=8");
  else check(i%2||j%2,"nonzero fine tag");
  if(Q===2){
    const c=[-j,i-j];
    const twice=i*(P[0][0]*c[0]+P[0][1]*c[1])+j*(P[1][0]*c[0]+P[1][1]*c[1]);
    check(twice===1,"all six first-layer n(z),p(z) have pairing 1/2");
  }
}
check(JSON.stringify(counts)==='{"2":6,"6":6,"8":6}',"complete tail census inside Q<9");
check(q(3,0) >=9 && 4*4>9,"q>=i²+j² excludes tail outside box");
check(94n*9n>16n*49n,"tail alone handles all Q>=9");
check(4n*8n<4n*49n && 94n*8n+4n*8n===16n*49n,"Q=8 nearest point via Lambda minimum");
check(8n*7n<=2n*34n && 2n*34n<=8n*9n-1n && 14n+4n-2n===16n,"Q=2 h14 half-integer nearest bound 7/2");
function monotoneSquareGate(h0,b,c){
  check(h0>b && 49n*(h0-b)**2n>c*h0 && 98n*(h0-b)>c,"positive increasing quadratic bound");
}
monotoneSquareGate(14n,4n,96n);
monotoneSquareGate(16n,12n,32n);
const  two=2n, detNumer=3n*two**78n*47n**2n, detDenom=49n**2n,
 ctrNum=49n**2n*2n**54n, ctrDen=3n*47n**2n;
check(49n>47n && 49n**2n*7n<47n**2n*12n,"strict lattice gain, strictly less than unrestricted");
const scale = 10n**60n;
function atanBox(q,n){
  let lo=0n,hi=0n;
  for(let k=0;k<n;k++){
    const den=BigInt(2*k+1)*q**BigInt(2*k+1);
    const f=scale/den, c=(scale+den-1n)/den;
    if(k%2){lo-=c;hi-=f;}else{lo+=f;hi+=c;}
  }
  const den=BigInt(2*n+1)*q**BigInt(2*n+1);
  if(n%2)lo-=(scale+den-1n)/den;else hi+=(scale+den-1n)/den;
  return [lo,hi];
}
const a=atanBox(5n,48), b=atanBox(239n,16);
const piLo=16n*a[0]-4n*b[1],piHi=16n*a[1]-4n*b[0];
const densityScale=10n**25n,floor=2369231998952n, fac=Array.from({length:33},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
const lhs=ctrDen*scale**66n*fac**2n;
check(floor**2n*lhs < ctrNum*piLo**66n*densityScale**2n &&
      (floor+1n)**2n*lhs > ctrNum*piHi**66n*densityScale**2n,"certified occupied density endpoints");
return {dimension:66,minimumSquared:16,detGram:[detNumer.toString(),detDenom.toString()],
 centreDensitySquared:[ctrNum.toString(),ctrDen.toString()],ratioToLattice:"49/47",
 occupiedDensityFloor:"2.369231998952e-13",occupiedDensityCeiling:"2.369231998953e-13",unrestrictedChanged:false,
 atlasPins:true,H,rootCounts:counts,pass:true};
}
console.log(JSON.stringify(main(dual,layers),null,2));
