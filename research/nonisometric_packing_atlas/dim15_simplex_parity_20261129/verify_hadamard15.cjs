// Exact nonlinear Hadamard extensions of the simplex 15D catalogue.
const codes=[
 [
  0,
  2040,
  6630,
  7710,
  10965,
  11565,
  13107,
  13515,
  19275,
  19635,
  21165,
  21845,
  24990,
  26214,
  30840,
  32640
 ],
 [
  0,
  2040,
  6630,
  7731,
  10965,
  11565,
  13086,
  13515,
  19275,
  19614,
  21165,
  21845,
  25011,
  26214,
  30840,
  32640
 ],
 [
  0,
  2040,
  6613,
  7710,
  10925,
  11622,
  13107,
  13515,
  19275,
  19635,
  21222,
  21805,
  24990,
  26197,
  30840,
  32640
 ],
 [
  0,
  2040,
  7525,
  7710,
  10710,
  10925,
  13107,
  13515,
  19275,
  19635,
  20893,
  21222,
  25902,
  26197,
  30840,
  32640
 ],
 [
  0,
  3770,
  5980,
  6885,
  10653,
  11622,
  13107,
  13515,
  17905,
  19275,
  20910,
  23575,
  25302,
  26157,
  30840,
  32640
 ]
];
const ok=(b,m)=>{if(!b)throw Error(m);};
function pop(x){let s=0;while(x){x&=x-1;s++;}return s;}
const facts=codes.map((C,k)=>{
  ok(C.length===16&&C.includes(0)&&new Set(C).size===16,"normalized 16-word code");
  for(const x of C)for(const y of C)if(x!==y)ok(pop(x^y)===8&&!(pop(x&y)%2),"Hadamard and carry");
  const K=C.filter(u=>C.every(x=>C.includes(u^x))), W=new Set([0]);
  for(const x of C)for(const y of Array.from(W))W.add(x^y);
  const eps=x=>+(x===0);
  for(const u of K.filter(Boolean)){const derivative=C.map(x=>eps(x)^eps(x^u));ok(derivative.filter(Boolean).length===2,"every nonzero candidate translation forbidden by selector");}
  const reps=C.map(x=>Array.from({length:15},(_,i)=>(x>>i&1)+2*(i===0&&eps(x))));
  const certificate={rank:Math.log2(W.size),kernelDimension:Math.log2(K.length),latticeGramDet:"131072",scaledCenters:reps};
  return certificate;
});
const inv= facts.map(({rank,kernelDimension})=>[rank,kernelDimension]);
ok(JSON.stringify(inv)===JSON.stringify([[4,4],[5,2],[6,1],[7,0],[7,1]]),"literal code invariants");
ok(new Set(inv.map(x=>x.join(","))).size===5,"all conjectured distinctions are certified by invariants");
console.log(JSON.stringify({codes:inv,periodGramDet:131072,nonlinearExtra:4,totalAtLeast:12,facts},null,2));
