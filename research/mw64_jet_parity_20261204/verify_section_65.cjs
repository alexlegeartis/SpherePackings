"use strict";
// Exact 65D primitive-coordinate section of the published 66D fine tilt.
// From repo root: node research/mw64_jet_parity_20261204/verify_section_65.cjs
const check=(test,msg)=>{if(!test)throw Error(msg);};
const pin66="f41eceeedd3515871a11c154e9e9c2cb0583a5e6";
function section65(parent){
  const D=2n,B=94n,b=49n,m=16n;
  check(parent.pass===true&&parent.dimension===66&&parent.minimumSquared===16&&parent.atlasPins===true,"pinned 66D premise");
  const detParNum=3n*D**78n*47n**2n,detParDen=49n**2n;
  check(parent.detGram[0]===String(detParNum)&&parent.detGram[1]===String(detParDen),"published 66D determinant");
  const horizontalDet=D**76n;
  // Integral coefficient (x,i,j) -> j is onto via (0,0,1).
  // Normal vector dual to the second vertical basis direction has
  // squared norm (B*A_2/b)^{-1}_{22}=2b/(3B).
  const norNum=2n*b,norDen=3n*B;
  const sectionDetNum=horizontalDet*2n*B,sectionDetDen=b;
  check(sectionDetNum*detParDen*norDen===sectionDetDen*detParNum*norNum,"primitive normal determinant agrees with direct Schur complement");
  check(sectionDetNum===47n*2n**78n&&sectionDetDen===49n,"reduced section determinant");
  // Radius squared is m/4. The ambient same-height MW64 Lambda
  // point at exact height 16 survives j=0 (certified in the pinned ancestor).
  const ctrNum=49n*D**52n,ctrDen=47n;
  check(ctrNum*sectionDetNum===ctrDen*sectionDetDen*(m/4n)**65n,"center density normalization");
  const oldLatticeSquared=D**52n,liveGeneralSquared=D**53n;
  check(ctrNum>ctrDen*oldLatticeSquared&&ctrNum<ctrDen*liveGeneralSquared,"lattice-only gain, both exact benchmark classes");
  const scale=10n**80n;
  function atan(q,n){
    let lo=0n,hi=0n;
    for(let i=0;i<n;i++){
      let t=BigInt(2*i+1)*q**BigInt(2*i+1),f=scale/t,c=(scale+t-1n)/t;
      if(i&1){lo-=c;hi-=f;}else{lo+=f;hi+=c;}
    }
    let t=BigInt(2*n+1)*q**BigInt(2*n+1),c=(scale+t-1n)/t;
    if(n&1)lo-=c;else hi+=c;
    return [lo,hi];
  }
  const p=atan(5n,64),q=atan(239n,24),
    piLo=16n*p[0]-4n*q[1],piHi=16n*p[1]-4n*q[0];
  const dfac=Array.from({length:33},(_,i)=>BigInt(2*i+1)).reduce((u,v)=>u*v,1n);
  // Vol(B_65)=2^33*pi^32/65!!; using 33 decimal places on occupied density.
  const unit=10n**33n,floor=653756674459306678361n,den=ctrDen*(dfac*scale**32n)**2n;
  const mul=ctrNum*(D**33n*unit)**2n;
  check(floor**2n*den<mul*piLo**64n&&mul*piHi**64n<(floor+1n)**2n*den,"directed rational occupancy bracket");
  return {dimension:65,minimumSquared:16,detGram:sectionDetNum+"/"+sectionDetDen,
    centreDensitySquared:ctrNum+"/"+ctrDen,ratioLattice:"7/sqrt(47)",unrestrictedChanged:false,
    occupiedDensityFloor:"6.53756674459306678361e-13",occupiedDensityCeiling:"6.53756674459306678362e-13",pass:true};
}
if(typeof require==="function"){
  const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto"),cp=require("node:child_process");
  const parent=path.join(__dirname,"verify_tilt_66.cjs"),buf=fs.readFileSync(parent);
  const sha=crypto.createHash("sha1").update("blob "+buf.length+"\0").update(buf).digest("hex");
  check(sha===pin66,"66D exact ancestor blob");
  console.log(JSON.stringify(section65(JSON.parse(cp.execFileSync(process.execPath,[parent],{encoding:"utf8"}))),null,2));
}
