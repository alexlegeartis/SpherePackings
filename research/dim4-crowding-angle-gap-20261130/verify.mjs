// Exact cover of sorted coordinate ratios of all v in S^3.
const B=1_000_000n,U=2048n;
function floorSqrt(x){if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b;}}
function certificate(Rn,Rd,S,T){
  // upper R=Rn/Rd, upper r=49/20; then s< S/B
  const a=49n,b=20n;
  const num=a*a*Rd*Rd+b*b*Rn*Rn-4n*b*b*Rd*Rd;
  const den=2n*a*b*Rn*Rd;
  if(!(B*num<S*den))throw Error("not an upper angular cutoff");
  const todo=[[0n,U,0n,U,0n,U,0]];
  let pass=0,skip=0,split=0,depth=0;
  while(todo.length){
    const [a,b,c,d,e,f,k]=todo.pop();depth=Math.max(k,depth);
    if(b<c||d<e){skip++;continue;}
    const lo=[U,a,c,e],hi=[U,b,d,f];
    const D=floorSqrt(2n*hi.reduce((z,x)=>z+x*x,0n)*B*B)+1n;
    let value=0n;
    for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
      for(const n of [lo[i]+lo[j],lo[i]-hi[j]]){
        const m=B*B*n-S*D;
        if(m>0n)value+=m*m;
      }
    if(value>T*T*D*D){pass++;continue;}
    const w=[b-a,d-c,f-e],i=w.findIndex(x=>w.every(y=>x>=y));
    if(w[i]<2n)throw Error("uncovered leaf");
    const j=i*2,x=[a,b,c,d,e,f,k+1],y=x.slice(),m=(x[j]+x[j+1])/2n;
    x[j+1]=m;y[j]=m;todo.push(x,y);split++;
  }
  return {pass,skip,split,depth};
}
const results=[
  certificate(501473n,250000n,613103n,225000n),
  certificate(54n,25n,630018n,180000n)
];
console.log(results);
