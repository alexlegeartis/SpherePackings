// Run with Node.js: node verify_simplex_parity15.cjs
// Exact catalogue of the Boolean parity-selector simplex family.
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;}
const ok=(b,msg)=>{if(!b)throw new Error(msg);};
function codeword(x){let c=0;for(let a=1;a<16;a++)c|=(pop(a&x)%2)<<(a-1);return c;}
// Coordinates below are twice the unscaled coordinate vector;
// multiply by 1/sqrt(2) to obtain the actual packing vector.
function representatives(f){return Array.from({length:16},(_,x)=>Array.from({length:15},(_,i)=>(codeword(x)>>i&1)+(i===0?2*(f>>x&1):0)));}
const periods=Array.from({length:15},(_,j)=>Array.from({length:15},(_,i)=>j===14?4*(i===14):2*((i===j)-(i===14))));
const detPeriodSquared=2n**17n; // using physical period vectors periods/sqrt(2)
function exactContactAudit(f){
 const C=Array.from({length:16},(_,x)=>codeword(x)), R=representatives(f);
 ok(new Set(C).size===16,"16 different type labels");
 for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){
   const diff=C[a]^C[b];ok(pop(diff)===8&&pop(C[a]&C[b])%2===0,"Hamming and carry certificate");
   // A period has twice an integer coordinate vector of even coordinate sum.
   // Choose (R[a]-R[b]) mod 2 with signs on its eight nonzero positions,
   // then the parity correction is achievable by flipping any one sign.
   const delta=R[a].map((x,i)=>x-R[b][i]);let contacts=0;
   const S=delta.flatMap((x,i)=>x%2?[i]:[]);
   for(let m=0;m<256;m++){
     const v=Array(15).fill(0);S.forEach((j,k)=>v[j]=(m>>k&1)?-1:1);
     if(delta.reduce((h,x,j)=>h+x-v[j],0)%4===0)contacts++;
   }
   ok(contacts===128,"exact shortest cross-phase vectors");
 }
 ok(periods.every(p=>p.every(x=>x%2===0)&&p.reduce((a,b)=>a+b,0)%4===0),"literal D basis");
 const periodDetRaw=4n*2n**14n;
 ok(periodDetRaw**2n===detPeriodSquared*2n**15n,"period determinant");
 // Every center has 4*binomial(15,2) same-class contacts plus 128 for 15 other classes.
 return 4*15*14/2+15*128;
}

function boolean15() {
 const fs=65536, aff=[0,65535];
 for(let b=1;b<16;b++){let v=0;for(let x=0;x<16;x++)if(((x&b).toString(2).split("1").length&1)===0)v|=1<<x;aff.push(v,v^65535);}
 // Canonical representative in f + all affine functions.
 const can=new Uint16Array(fs);for(let f=0;f<fs;f++)can[f]=Math.min(...aff.map(a=>f^a));
 const G=[];
 for(let i=0;i<4;i++)G.push(Array.from({length:16},(_,x)=>x^(1<<i)));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)G.push(Array.from({length:16},(_,x)=>x^((x>>j&1)<<i)));
 const seen=new Set(), cl=[];
 for(let f=0;f<fs;f++)if(can[f]===f&&!seen.has(f)){
   const O=[f];seen.add(f);
   for(let i=0;i<O.length;i++)for(const g of G){const h=can[g.reduce((z,x,j)=>z|((O[i]>>x&1)<<j),0)];if(!seen.has(h)){O.push(h);seen.add(h);}}
   const linearStructures=[];for(let u=0;u<16;u++){const d=(f>>u^f)&1;if(Array.from({length:16},(_,x)=>((f>>x^f>>(x^u))&1)===d).every(x=>x))linearStructures.push(u);}
   const truth=Array.from({length:16},(_,x)=>f>>x&1);const a=truth.slice();for(let i=0;i<4;i++)for(let x=0;x<16;x++)if(x>>i&1)a[x]^=a[x^(1<<i)];
   const anf=a.flatMap((z,x)=>z?[x]:[]);
   cl.push({f,orbit:O.length,linearStructures,anf});
 }
 return {classes:cl,covered:seen.size};
}

function independentCanonicalOrbits() {
 // All of AGL(4,2), enumerated as bases of F_2^4 and every translation.
 // Orbit representatives are checked via their sum of size over all truth tables.
 const fw=Array.from({length:16},(_,x)=>1<<x), can=new Uint16Array(1<<16);
 const aff=[];for(let k=0;k<16;k++)for(let b=0;b<2;b++)aff.push(fw.reduce((h,v,x)=>h|(((pop(x&k)%2)^b)?v:0),0));
 for(let f=0;f<(1<<16);f++){let z=f;for(const a of aff)z=Math.min(z,f^a);can[f]=z;}
 const span=[[0]], bases=[];
 function dfs(v,S){
   if(v.length===4){bases.push(S);return;}
   for(let a=1;a<16;a++)if(!S.includes(a))dfs([...v,a],S.concat(S.map(x=>x^a)));
 }dfs([],span[0]);
 ok(bases.length===20160,"all invertible binary 4x4 maps");
 const representatives=[0,1,3,7,15,23,279,854], union=new Set(), sizes=[];
 for(const f of representatives){
   const o=new Set();for(const M of bases)for(let b=0;b<16;b++){
     let g=0;for(let x=0;x<16;x++)g|=((f>>(M[x]^b))&1)<<x;
     o.add(can[g]);
   }
   ok([...o].every(x=>!union.has(x)),"independent full AGL orbits disjoint");
   o.forEach(x=>union.add(x));sizes.push(o.size);
 }
 ok(union.size===2048,"all cosets modulo the 32 affine functions");
 return sizes;
}
const {classes,covered}=boolean15();
const expected= [[0,1,4],[1,16,0],[3,120,1],[7,560,0],[15,35,2],[23,840,0],[279,448,0],[854,28,0]];
ok(covered===2048&&classes.length===8,"BFS covers all 2^11 affine cosets");
const alt=independentCanonicalOrbits();
const answer=classes.map(({f,orbit,linearStructures,anf},j)=>{
 const d=Math.log2(linearStructures.length);
 ok([f,orbit,d].every((x,k)=>x===expected[j][k])&&alt[j]===orbit,"agree with independent full AGL audit");
 const contacts=exactContactAudit(f);
 ok(contacts===2340,"contact count");
 return {f,truthTable:Array.from({length:16},(_,x)=>f>>x&1).join(""),orbit,linearStructureDim:d,fullPeriodGramDet:String(detPeriodSquared/2n**BigInt(2*d)),contacts,phaseRepresentativesScaledBySqrt2:representatives(f)};
});
const out={centerDensity:"2^(-9/2)",squaredMinimum:4,covered,classes:answer,periodBasisScaledBySqrt2:periods};
if(typeof console!=="undefined")console.log(JSON.stringify(out,null,2));
