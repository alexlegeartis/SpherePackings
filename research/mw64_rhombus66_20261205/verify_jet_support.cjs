"use strict";

// Separate negative result. Not an input to the rhombus certificate.
const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const file = path.join(__dirname, "../mw64_jet_parity_20261204/verify.cjs");
const src = fs.readFileSync(file);
assert.equal(crypto.createHash("sha1").update("blob " + src.length + "\0").update(src).digest("hex"),
    "156290c425c5e1987c339b89080ccbffb7931328");
const entry = " return {check};";
const original = src.toString();
assert.equal(original.split(entry).length,2);
const extended = original.replace(entry, `
 function allTags12(){
   const counts = Array(q).fill(0), checked = [0,0,0,0];
   const scale = [];
   for(let i=0;i<11;i++)for(let j=0;j<3;j++)
      scale.push(mul(pow(exp[93*i],-6),exp[341*j]));
   if(new Set(scale).size!==33 || !scale.every(x=>pow(x,33)===1))
      throw Error("the full scaling multiplier group");
   for(let e=0;e<31;e++) {
     const a6 = exp[e];
     for(let a5=0;a5<q;a5++) {
       const F = mul(s4[a5],pow(a6,-8)) ^ mul(155,pow(a6,-1));
       const {cmp,rank} = complementDist(a6,a5);
       for(const a4 of cmp) for(const [aa,bb] of inner(a6,a5,a4,false,false,checked)) {
         if(aa[7]!==a6 || aa[6]!==a5 || aa[5]!==a4 || bb[9]===0) throw Error("atlas lift");
         for(const s of scale) counts[mul(s,F)] += 2**rank;
       }
     }
   }
   return {counts,checked};
 }
 return {check,allTags12};
`);
const parent = {exports:{}};
vm.runInNewContext(extended + `
module.exports.atlas = atlas12or14().allTags12();
`, {module:parent, console:{log(){}}}, {filename:file});

const {result,atlas}=parent.exports;
assert(result.pass);
const {counts,checked}=atlas;
assert.equal(checked.join(","),"63457,253828,9408,5292");
assert.equal(counts.reduce((a,b)=>a+b),44706816);
assert(counts[0]===0 && counts.slice(1).every(n=>n>0));
console.log(JSON.stringify({pass:true, tags:1024, absent:[0],
    chartTests:Array.from(checked), unsignedTotal:counts.reduce((a,b)=>a+b),
    smallestNonzeroCount:Math.min(...counts.slice(1))}));
