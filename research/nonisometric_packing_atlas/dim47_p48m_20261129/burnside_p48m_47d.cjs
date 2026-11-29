// Run with: node burnside_p48m_47d.cjs
// Exact Gram G from https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48m.html
// Ambient minimum and isometry group order are published inputs; see accompanying proof.
const Graw = [
  [6,-2,1,2,-1,-1,-3,1,1,-1,2,-3,2,0,1,-2,-3,-2,2,-2,-3,-2,-1,1,0,2,1,0,-2,2,-2,-2,3,2,1,-2,1,3,3,2,-3,3,0,-3,-2,0,2,-2],
  [-2,8,-1,-2,-2,1,0,-3,-2,3,2,2,2,-2,3,0,-2,3,-4,0,4,4,-3,1,2,1,2,0,2,0,-1,3,-4,-1,-4,2,0,-4,-2,-3,1,0,0,-1,3,3,-4,3],
  [1,-1,6,-2,0,-3,0,2,-2,2,-1,-3,-2,1,-2,2,-3,-2,-2,2,-3,-1,-1,0,-1,2,1,2,-3,0,1,-1,0,-1,-1,0,0,0,-2,2,2,-2,2,-1,0,-1,2,2],
  [2,-2,-2,6,1,2,-3,1,0,-3,0,1,1,1,2,-3,1,-2,4,-2,0,-3,1,2,-2,1,0,-1,2,1,1,-2,0,2,2,-2,-1,1,1,0,-1,3,-1,-1,-1,-2,2,-1],
  [-1,-2,0,1,6,-2,-2,2,-2,-2,1,2,-3,-1,-1,0,2,-3,0,1,-1,-3,2,-2,-3,0,-1,2,1,-2,-1,0,0,-2,3,-1,-3,-2,1,2,1,-2,2,2,-2,-3,-1,-2],
  [-1,1,-3,2,-2,6,2,0,1,0,-1,2,1,2,1,0,1,1,1,-2,3,2,0,2,1,-1,1,-2,2,0,1,1,0,0,-2,0,0,1,1,-2,1,2,-3,-1,0,1,1,1],
  [-3,0,0,-3,-2,2,8,-1,2,3,-1,1,0,1,-3,4,2,2,-2,2,3,3,2,1,1,-2,-2,1,-1,-1,0,0,2,-2,-2,0,2,0,-2,0,0,-2,-1,2,0,0,1,0],
  [1,-3,2,1,2,0,-1,6,-1,0,-1,0,-1,0,-1,-1,0,-2,2,1,-2,-3,0,1,-2,-1,-1,0,-1,-1,0,0,1,0,2,-2,0,1,0,1,3,-2,2,0,-3,-3,2,0],
  [1,-2,-2,0,-2,1,2,-1,6,-2,-1,0,2,1,-1,0,1,2,3,0,1,2,2,1,0,-1,-2,0,0,2,-1,0,3,2,2,-1,1,4,2,1,-3,1,-1,0,-1,2,2,-3],
  [-1,3,2,-3,-2,0,3,0,-2,6,1,0,0,0,-1,1,-1,1,-3,2,1,1,-2,1,1,0,1,1,-2,0,0,0,0,-2,-4,1,2,-2,-2,-1,1,-1,1,-1,1,1,-1,3],
  [2,2,-1,0,1,-1,-1,-1,-1,1,6,1,2,-3,2,-1,-1,0,-1,-1,0,0,0,0,1,0,0,2,-1,1,-3,0,0,-1,-1,0,0,-2,1,1,-3,2,1,-1,-1,0,-3,-1],
  [-3,2,-3,1,2,2,1,0,0,0,1,6,0,-1,1,0,3,1,0,0,4,1,2,0,-1,-2,-2,0,3,-1,0,1,-1,-1,0,0,-1,-3,-1,-1,1,-1,0,2,0,-1,-2,0],
  [2,2,-2,1,-3,1,0,-1,2,0,2,0,6,-1,2,-2,-1,2,1,-2,1,2,0,3,1,-1,-1,-1,0,1,-1,0,0,2,0,0,2,1,0,-1,-2,3,0,-1,0,2,-1,-1],
  [0,-2,1,1,-1,2,1,0,1,0,-3,-1,-1,6,-3,1,0,-2,1,0,0,0,0,1,-1,1,2,0,0,1,2,-2,1,0,0,0,0,2,1,1,1,2,-2,-1,0,2,3,1],
  [1,3,-2,2,-1,1,-3,-1,-1,-1,2,1,2,-3,6,-2,-1,2,0,-2,1,1,-2,1,1,1,0,-1,2,0,0,2,-3,1,-1,0,0,-1,0,-2,-1,1,0,-1,1,0,-2,1],
  [-2,0,2,-3,0,0,4,-1,0,1,-1,0,-2,1,-2,6,0,0,-3,1,0,3,1,-1,0,0,0,1,0,-2,0,0,1,-2,-2,1,0,0,-1,1,1,-2,-1,1,1,0,1,1],
  [-3,-2,-3,1,2,1,2,0,1,-1,-1,3,-1,0,-1,0,6,1,2,1,1,-1,3,-1,-1,-2,-3,-1,1,-1,1,0,1,-1,2,0,0,-1,0,-1,0,-1,0,3,0,-1,-1,-2],
  [-2,3,-2,-2,-3,1,2,-2,2,1,0,1,2,-2,2,0,1,6,0,1,2,4,-1,1,2,-1,-1,-1,1,0,0,3,-1,1,-1,2,2,0,-1,-2,-1,-1,0,1,2,2,-2,1],
  [2,-4,-2,4,0,1,-2,2,3,-3,-1,0,1,1,0,-3,2,0,8,0,-2,-2,1,2,-2,0,-1,-1,1,3,0,-1,2,4,3,-1,1,3,1,0,-1,3,-1,0,-1,-1,2,-2],
  [-2,0,2,-2,1,-2,2,1,0,2,-1,0,-2,0,-2,1,1,1,0,6,1,0,0,1,-1,1,-1,3,0,0,0,0,0,-1,1,-1,0,-1,-2,1,1,-3,2,1,0,0,1,0],
  [-3,4,-3,0,-1,3,3,-2,1,1,0,4,1,0,1,0,1,2,-2,1,8,2,0,1,1,-1,-1,0,3,0,0,1,-2,-1,-1,-1,0,-2,-2,-2,0,-1,-1,1,0,1,-1,0],
  [-2,4,-1,-3,-3,2,3,-3,2,1,0,1,2,0,1,3,-1,4,-2,0,2,8,-1,1,2,0,0,0,2,0,-1,3,-1,0,-3,3,1,0,0,-1,0,0,-2,0,2,4,-1,2],
  [-1,-3,-1,1,2,0,2,0,2,-2,0,2,0,0,-2,1,3,-1,1,0,0,-1,6,0,-1,-2,-3,1,0,-1,1,-2,2,-1,2,-1,-2,0,0,2,-1,0,0,2,-1,-2,1,-3],
  [1,1,0,2,-2,2,1,1,1,1,0,0,3,1,1,-1,-1,1,2,1,1,1,0,6,-1,1,0,1,1,1,0,0,0,1,0,-1,1,1,-1,0,0,2,0,-1,0,0,2,1],
  [0,2,-1,-2,-3,1,1,-2,0,1,1,-1,1,-1,1,0,-1,2,-2,-1,1,2,-1,-1,6,-1,1,-2,-1,1,0,0,-1,0,-2,1,1,-1,0,-1,-1,1,-2,-1,1,2,-1,1],
  [2,1,2,1,0,-1,-2,-1,-1,0,0,-2,-1,1,1,0,-2,-1,0,1,-1,0,-2,1,-1,6,2,2,0,1,0,0,0,0,-1,0,-1,0,1,1,-1,1,0,-2,1,1,1,0],
  [1,2,1,0,-1,1,-2,-1,-2,1,0,-2,-1,2,0,0,-3,-1,-1,-1,-1,0,-3,0,1,2,6,0,0,1,0,0,-1,0,-2,1,-1,0,1,0,1,2,-1,-3,1,2,0,2],
  [0,0,2,-1,2,-2,1,0,0,1,2,0,-1,0,-1,1,-1,-1,-1,3,0,0,1,1,-2,2,0,6,-1,0,-1,0,0,-2,0,-1,-2,-1,0,3,-1,-1,2,0,-1,0,0,-1],
  [-2,2,-3,2,1,2,-1,-1,0,-2,-1,3,0,0,2,0,1,1,1,0,3,2,0,1,-1,0,0,-1,6,-1,0,1,-2,1,1,0,-1,-1,0,-1,1,0,-2,1,1,0,0,1],
  [2,0,0,1,-2,0,-1,-1,2,0,1,-1,1,1,0,-2,-1,0,3,0,0,0,-1,1,1,1,1,0,-1,6,-1,-1,0,2,0,0,1,1,0,0,-2,3,-1,-2,0,2,1,0],
  [-2,-1,1,1,-1,1,0,0,-1,0,-3,0,-1,2,0,0,1,0,0,0,0,-1,1,0,0,0,0,-1,0,-1,6,-1,-2,0,-1,1,-1,0,-2,-1,2,0,0,0,2,0,1,2],
  [-2,3,-1,-2,0,1,0,0,0,0,0,1,0,-2,2,0,0,3,-1,0,1,3,-2,0,0,0,0,0,1,-1,-1,6,-2,-1,-1,2,0,-1,0,-2,2,-2,1,1,1,1,-3,1],
  [3,-4,0,0,0,0,2,1,3,0,0,-1,0,1,-3,1,1,-1,2,0,-2,-1,2,0,-1,0,-1,0,-2,0,-2,-2,8,0,1,-2,1,4,4,2,-2,1,-1,-1,-2,-1,3,-3],
  [2,-1,-1,2,-2,0,-2,0,2,-2,-1,-1,2,0,1,-2,-1,1,4,-1,-1,0,-1,1,0,0,0,-2,1,2,0,-1,0,6,1,0,2,2,0,0,-1,2,-1,0,0,0,2,0],
  [1,-4,-1,2,3,-2,-2,2,2,-4,-1,0,0,0,-1,-2,2,-1,3,1,-1,-3,2,0,-2,-1,-2,0,1,0,-1,-1,1,1,8,-3,-1,2,1,2,-1,-1,2,2,-2,-1,1,-4],
  [-2,2,0,-2,-1,0,0,-2,-1,1,0,0,0,0,0,1,0,2,-1,-1,-1,3,-1,-1,1,0,1,-1,0,0,1,2,-2,0,-3,6,1,-1,-1,-1,1,0,-1,1,2,2,-2,2],
  [1,0,0,-1,-3,0,2,0,1,2,0,-1,2,0,0,0,0,2,1,0,0,1,-2,1,1,-1,-1,-2,-1,1,-1,0,1,2,-1,1,6,1,-1,-1,-1,0,0,1,0,0,0,1],
  [3,-4,0,1,-2,1,0,1,4,-2,-2,-3,1,2,-1,0,-1,0,3,-1,-2,0,0,1,-1,0,0,-1,-1,1,0,-1,4,2,2,-1,1,8,3,1,-2,1,-1,-2,-1,1,4,-2],
  [3,-2,-2,1,1,1,-2,0,2,-2,1,-1,0,1,0,-1,0,-1,1,-2,-2,0,0,-1,0,1,1,0,0,0,-2,0,4,0,1,-1,-1,3,8,2,-3,2,-1,-2,-2,2,1,-2],
  [2,-3,2,0,2,-2,0,1,1,-1,1,-1,-1,1,-2,1,-1,-2,0,1,-2,-1,2,0,-1,1,0,3,-1,0,-1,-2,2,0,2,-1,-1,1,2,6,-2,-1,1,0,-3,-1,3,-2],
  [-3,1,2,-1,1,1,0,3,-3,1,-3,1,-2,1,-1,1,0,-1,-1,1,0,0,-1,0,-1,-1,1,-1,1,-2,2,2,-2,-1,-1,1,-1,-2,-3,-2,8,-2,0,1,1,-1,0,3],
  [3,0,-2,3,-2,2,-2,-2,1,-1,2,-1,3,2,1,-2,-1,-1,3,-3,-1,0,0,2,1,1,2,-1,0,3,0,-2,1,2,-1,0,0,1,2,-1,-2,8,-3,-3,1,2,0,0],
  [0,0,2,-1,2,-3,-1,2,-1,1,1,0,0,-2,0,-1,0,0,-1,2,-1,-2,0,0,-2,0,-1,2,-2,-1,0,1,-1,-1,2,-1,0,-1,-1,1,0,-3,6,1,-1,-1,-2,-1],
  [-3,-1,-1,-1,2,-1,2,0,0,-1,-1,2,-1,-1,-1,1,3,1,0,1,1,0,2,-1,-1,-2,-3,0,1,-2,0,1,-1,0,2,1,1,-2,-2,0,1,-3,1,6,0,-2,-2,-1],
  [-2,3,0,-1,-2,0,0,-3,-1,1,-1,0,0,0,1,1,0,2,-1,0,0,2,-1,0,1,1,1,-1,1,0,2,1,-2,0,-2,2,0,-1,-2,-3,1,1,-1,0,6,2,-2,3],
  [0,3,-1,-2,-3,1,0,-3,2,1,0,-1,2,2,0,0,-1,2,-1,0,1,4,-2,0,2,1,2,0,0,2,0,1,-1,0,-1,2,0,1,2,-1,-1,2,-1,-2,2,8,-1,0],
  [2,-4,2,2,-1,1,1,2,2,-1,-3,-2,-1,3,-2,1,-1,-2,2,1,-1,-1,1,2,-1,1,0,0,0,1,1,-3,3,2,1,-2,0,4,1,3,0,0,-2,-2,-2,-1,8,0],
  [-2,3,2,-1,-2,1,0,0,-3,3,-1,0,-1,1,1,1,-2,1,-2,0,0,2,-3,1,1,0,2,-1,1,0,2,1,-3,0,-4,2,1,-2,-2,-2,3,0,-1,-1,3,0,0,8]
];

function sha256(s) {
 const K=[],H=[]; for(let p=2; K.length<64;p++){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;if(H.length<8)H.push((Math.sqrt(p)%1*4294967296)>>>0);K.push((Math.cbrt(p)%1*4294967296)>>>0);}
 const a=[...s].map(x=>x.charCodeAt(0));if(a.some(x=>x>127))throw Error("nonascii");const bitLength=a.length*8; a.push(128);while(a.length%64!==56)a.push(0);for(let i=7;i>=0;i--)a.push(Math.floor(bitLength/2**(i*8))&255);
 const R=(x,k)=>(x>>>k)|(x<<(32-k));
 for(let i=0;i<a.length;i+=64){const W=Array.from({length:16},(_,j)=>a[i+4*j]*2**24+a[i+4*j+1]*2**16+a[i+4*j+2]*256+a[i+4*j+3]);for(let j=16;j<64;j++){const x=W[j-15],y=W[j-2];W[j]=((R(y,17)^R(y,19)^(y>>>10))+W[j-7]+(R(x,7)^R(x,18)^(x>>>3))+W[j-16])>>>0;}let [A,B,C,D,E,F,G,J]=H;for(let j=0;j<64;j++){const t1=(J+(R(E,6)^R(E,11)^R(E,25))+((E&F)^(~E&G))+K[j]+W[j])>>>0,t2=((R(A,2)^R(A,13)^R(A,22))+((A&B)^(A&C)^(B&C)))>>>0;[A,B,C,D,E,F,G,J]=[(t1+t2)>>>0,A,B,C,(D+t1)>>>0,E,F,G];}for(const [j,x] of [A,B,C,D,E,F,G,J].entries())H[j]=(H[j]+x)>>>0;}
 return H.map(x=>x.toString(16).padStart(8,"0")).join("");
}

function verify(Graw) {
  function ok(c,msg) { if(!c) throw new Error(msg); }
  const equal = (a,b) => a.length===b.length && a.every((x,i)=>x===b[i]);
  ok(Graw.length===48 && Graw.every(r=>r.length===48),"matrix shape");
  ok(Graw.every((r,i)=>r.every((x,j)=>Number.isInteger(x)&&x===Graw[j][i])&&r[i]%2===0),"integral, symmetric, even");
  const canonical=Graw.map(r=>r.join(" ")).join("\n")+"\n";
  const expectedHash="ba2c5b03052669f765c8004147397904f327405d1fb5365f73473d5721cd2d44";
  ok(sha256(canonical)===expectedHash,"catalogue matrix hash");
  const G=Graw.map(r=>r.map(BigInt));
  function detPD(A) {
    const n=A.length,m=A.map(r=>r.slice()); let previous=1n;
    for(let k=0;k<n-1;k++){
      const p=m[k][k]; ok(p>0n,"positive leading minor");
      for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
        const b=m[i][j]*p-m[i][k]*m[k][j]; ok(b%previous===0n,"Bareiss division");m[i][j]=b/previous;
      }
      previous=p;
    }
    ok(m[n-1][n-1]>0n,"positive determinant"); return m[n-1][n-1];
  }
  ok(detPD(G)===1n,"ambient determinant 1");
  // Catalogue indexing is 1-based: normal w=e_2 and contact lift v=e_6.
  const w=1, v=5, h=G[w], I=Array.from({length:48},(_,j)=>j).filter(j=>j!==v);
  ok(G[w][w]===8n && G[v][v]===6n && h[v]===1n,"literal normal/contact lift");
  // Period basis b_j=e_j-h_j e_v, j != v. Appending e_v gives a unimodular
  // shear of the catalogue basis. The complete kernel is therefore certified.
  const H=I.map(i=>I.map(j=>G[i][j]-h[i]*G[v][j]-h[j]*G[i][v]+h[i]*h[j]*G[v][v]));
  ok(detPD(H)===8n,"period determinant 8, covolume sqrt(8)");
  // 8p = 8v-w. In the b basis its w coordinate is -1, so p has exact order 8.
  ok(h[w]===8n && G[w][v]===1n && w!==v,"8p=-b_w, primitive");
  const minSquaredNumerator=64n*G[v][v]-16n*G[v][w]+G[w][w];
  ok(minSquaredNumerator===376n,"contact projected squared length 376/64=47/8");
  const centerSquared=[47n**47n,2n**236n], latticeCenterSquared=[3n**46n,2n**48n];
  ok(centerSquared[0]*latticeCenterSquared[1]>centerSquared[1]*latticeCenterSquared[0],"comparison to lattice-only row");

  // Theta series: work mod q^5, q=e^{2*pi*i*tau}. Weight-24 basis
  // E4^6, E4^3 Delta, Delta^2. q and q^2 coefficients vanish by min 6.
  const mul=(a,b)=>a.map((_,i)=>{let sum=0n;for(let j=0;j<=i;j++)sum+=a[j]*b[i-j];return sum;});
  const E=[1n,240n,2160n,6720n,17520n], D=[0n,1n,-24n,252n,-1472n];
  const E3=mul(mul(E,E),E), E6=mul(E3,E3), ED=mul(E3,D), D2=mul(D,D);
  const a=-E6[1], b=-(E6[2]+a*ED[2]);
  const theta=E6.map((x,i)=>x+a*ED[i]+b*D2[i]);
  ok(a===-1440n && b===125280n && equal(theta,[1n,0n,0n,52416000n,39007332000n]),"theta coefficients");
  // Venkov's 11-design theorem. M_j=sum over norm-6 x of (x dot w)^(2j).
  const M=Array.from({length:5},(_,j)=>{
    let num=theta[3]*48n**BigInt(j),den=1n;
    for(let i=0;i<j;i++){num*=BigInt(2*i+1);den*=BigInt(48+2*i);}
    ok(num%den===0n,"integer spherical moment");return num/den;
  });
  const c=[];
  // Indicator polynomial for absolute pairing t on the support {0,1,2,3,4}.
  for(let t=1;t<=4;t++){
    let p=[0n,1n], den=BigInt(t*t);
    for(let i=1;i<=4;i++)if(i!==t){
      const next=Array(p.length+1).fill(0n);
      for(let j=0;j<p.length;j++){next[j]-=p[j]*BigInt(i*i);next[j+1]+=p[j];}
      p=next;den*=BigInt(t*t-i*i);
    }
    const num=p.reduce((s,x,j)=>s+x*M[j],0n);
    ok(num%(2n*den)===0n,"integer signed height count"); c.push(num/(2n*den));
  }
  const c0=M[0]-2n*c.reduce((s,x)=>s+x,0n), count=theta[4]/1200n;
  ok(equal([c0,...c],[20582240n,12816384n,2905728n,192512n,2256n]),"full signed height distribution");
  for(let j=1;j<=4;j++){
    ok(2n*c.reduce((s,x,i)=>s+x*BigInt(i+1)**BigInt(2*j),0n)===M[j],"Vandermonde replay");
  }
  ok(theta[4]%1200n===0n && count===32506110n,"orbit lower bound");
  return {
    ambientDet:"1", sectionDet:"8", gramSha256:expectedHash, phaseOrder:"8",
    squaredMinimum:"47/8", centerDensity:"47^(47/2)/2^118",
    theta:{a:String(a),b:String(b),coefficients:theta.map(String)},
    M:M.map(String), signedHeightCounts:[c0,...c].map(String), contactCount:String(c[0]), orbitLowerBound:String(count)
  };
}


// Six GROUP_GENERATORS from the same catalogue, in its order and using row vectors.
// Compact literal encoding: every character is one matrix entry, alphabet 0..v, decoded minus 16.
const literalGenerators=`
cdggcgfhhfiihffggfegfffggihghgfggggggggggggggggg
iiahgdijdgfefihhehghghjffgggfihhgggggggggggggggg
hickecgjgghedhfhggfghihggfggfghhgggggggggggggggg
efigjiheihfijghgeggheeffhhgfggfggggggggggggggggg
hhjfkhgeihfggghfhghfggfhhfgggfgfgggggggggggggggg
fgffeghggfhhggggffghffggfhgfgggggggggggggggggggg
ihfgfghgffggfgggggghggggffgggghggggggggggggggggg
ghihifgfihgffggghghehgfhhfgggfgggggggggggggggggg
eehfcgggfeiigggfgfghggggfhhfgffggggggggggggggggg
iidihfhhfhfefhghfhgggghfgffhghhhgggggggggggggggg
ffffhhhgggghihhgehfheegfghgghhgggggggggggggggggg
hghejhieggfhhhiffghhffgggggfgggggggggggggggggggg
eegfhigffgfhjghhehghfegfghggghfggggggggggggggggg
fhfhdfghhfigeggggeghghggfggfffgggggggggggggggggg
gfdggfhhegfhihghehfhffhfghgggighgggggggggggggggg
ihegdfghfehgegfghffhghghffgggghggggggggggggggggg
ihjekjhdggehhghfghhgfffggffggggfgggggggggggggggg
hgegefhhdfggghggfhghggiffgggghghgggggggggggggggg
delfijgdihgijghffghgfeffhhgfhfeggggggggggggggggg
jjejidihfhfeeihgfhhghiifgeggfghhgggggggggggggggg
hhefgejhffggfhifffhhghhgfghffghggggggggggggggggg
hgdgdfghdfggghghfggiggiffgggghghgggggggggggggggg
gfjeijgdhfgihfgfggghffehgggfgfgfgggggggggggggggg
ghcjheihfhfghihichgiffiegggffhgigggggggggggggggg
gfffegghffhggffgggfgggggfhgghhhggggggggggggggggg
fgbicdhjffhhfhggefeifhiffhhffhghgggggggggggggggg
fhdhcegjgfifegfggffgghhgfhgggggggggggggggggggggg
ggciedhifghgfihgegfighiffghffgghgggggggggggggggg
ihifkhhegheghghgggiggggghfgggggggggggggggggggggg
fheifeiigghggihgegghfgheghgfggghgggggggggggggggg
gggghhgfggggggggfgghggggggfffggggggggggggggggggg
hhbhdcgjdggfeighfhgghhjgfgggfhghgggggggggggggggg
cf7h4ecmdcje9fdhggcehjhichfifhgeighgiefihghehgff
abrcjmdbkiiimeheieifgeegiiifieeggggfgggffffhgghg
jergqij9ijcklfifhhjggdfgkfhfheehehfgfihfggfgfhfh
ghgfgiffgggghgggfghhffgfggfggggggfggggggggghgghg
cglefidehijfhgggifjdhgfghgghhfgggghfgghfgfghgfif
cegiafchggjgefdhhgfehhghghghgffggggfhggghggggggf
bhaf3edmecleagfghdefhjhhchghfggeigihheghgghfhfgf
efmfiigekgiiifheheghffeghgifhegggggggggffgfhgghg
jkbjjdgiehdcchgifiheiiihgeehehhghggghgfhgggfghfg
deefeiggffgiigghdgfieegffiffghfgggggggghgggfggfg
ggigifhfihighihfgghggggghghfgfggfgggfghegfghgfhg
geubolg9kjgilfjdkekfheehjfifidfgfhggfhhefffhgghg
fgckeefjeigefigiehehghjfggfggigihhggggggggggggff
jibhdekjedggfiigeffkfgieeggffhgggggifgggggggggfh
fhcjcffihehgefehffehfhfgfgggfghghfgghffhgggggggg
ficjfediejhbdifjfhheiijggfehfhhihhhfhfgggfgfgggf

hgggggggggghgggggggggggggggggggggggggggggggggggg
ffhghhgfgggghgggfggggggggggggggggggggggggggggggg
ggggggghgggggggggggggggggggggggggggggggggggggggg
ggfggggggggggggggggggggggggggggggggggggggggggggg
ggfghgggghgfgggggggggggggggggggggggggggggggggggg
eegfdggggfhhgghfgffhgghgfhhfggfggggggggggggggggg
gghgfggggggggggghggggggggggggggggggggggggggggggg
fefedgghffhhgghfgffhgghgfhhfggfggggggggggggggggg
ggggffggggghgggggggggggggggggggggggggggggggggggg
gghgghgggggggggggggggggggggggggggggggggggggggggg
gggggggggghgghgggggggggggggggggggggggggggggggggg
ggfgighgfhffhhhgfhgggghfggggghgggggggggggggggggg
gfhfghffggghhggggggggggggggggggggggggggggggggggg
gggghggghhfggghggggggggggggggggggggggggggggggggg
fgggfggggfhggggggfgggggggggggggggggggggggggggggg
gghggggggggggggghggggggggggggggggggggggggggggggg
ghgggggggggfgggghggggggggggggggggggggggggggggggg
fghgfggggfhggggggggggggggggggggggggggggggggggggg
hgfffgggffghggggggghgggggggggggggggggggggggggggg
ghihihgfhhgfgggggghgggfghffggfgggggggggggggggggg
ffghgfggghgfgggggggfhhgggggggggggggggggggggggggg
ggjgjhgehhfghghggghggggghfgggggggggggggggggggggg
ghfhgfghghgfghggghgggghfgggggggggggggggggggggggg
ffiefiffhfhhgfgfhfggggfhgggggfgfgggggggggggggggg
fglfiigeiggghghfhghfgffghggghfffgggggggggggggggg
fgihihgfihgghfgggfhgggfghggggfgggggggggggggggggg
edifgjfehggiifggfgfhfefgghgghgfggggggggggggggggg
fgfihggghigghhghegghffgfhgfgggghgggggggggggggggg
hhfhhfhggggffgggggggghgggfgggghggggggggggggggggg
gggfgggggfghggggggggggfhgggggggfgggggggggggggggg
fhghggghhggfgggggggggggfgggggggggggggggggggggggg
eegedggggeihgfgfgefhggghfhhfgggggggggggggggggggg
jghghhgfghfhgffghhggggggggggggggfggggggggggggggg
jidhifigefehghghdihhfggfgffgfhhggfgggggggggggggg
gfhehhgfhfghhfgfhgfgffehgggghggfggfggggggggggggg
eehffgeggghggffghggfhhghghhggggggggfgggggggggggg
jhhfgfhgffggfgggighfhhfhgfgggghgggggfggggggggggg
fedgaefigeiieffggfehghghehhffggggggggfgggggggggg
hhfhhgggihggfgggggfgfgggggggggggggggggfggggggggg
gghhjghgiigghhhgfhggffgfhggghggggggggggfgggggggg
edicejgffegiifhegefiffggfhhfhgfgggggggggfggggggg
ggiegifehfhhgggfhfhgggfhgggggfgfgggggggggfgggggg
ffifiiffhhggifgggggggffgggggggggggggggggggfggggg
jidgiehhdgeefhghgihfhhhggffhfhhggggggggggggfgggg
giggghhfgeghggfgfggheffgggfggghgggggggggggggfggg
fghgghffigghhggggffhfgfggggggggggggggggggggggfgg
ggfiffhhhgghfgggfgfhfggggggfggggggggggggggggggfg
gifhfehigfhfdhgggggfghghgfgggghggggggggggggggggf

hfgfhggfggghggggggggggfhgggggghggggggggggggggggg
fghhgggfgggggggggghggggghggggffggggggggggggggggg
gifigehihghffhggggggghgfgggggghggggggggggggggggg
geidgifeggghhfgghfgggffhgggghggggggggggggggggggg
hhegffhiffgffgggggfgghhgfgggghhggggggggggggggggg
gfjeeifegfhhgfffifgggffhgggghffggggggggggggggggg
hiihjhgfghefhhgggihfgfgfhffhggfggggggggggggggggg
hhgfegghgehgefffiffgghfhfggggghfgggggggggggggggg
hggghggfggfhggggggggggfhgfggfggggggggggggggggggg
fgfhffghfgggghggfhgggghfghggggfggggggggggggggggg
hgfghfhgfgfgghhgfhgggghggggggggggggggggggggggggg
ggggfgggfgfggggggggggghgggggggfggggggggggggggggg
hghgiggeggfhgggggghgggfhhfggffgggggggggggggggggg
fffgdfghgfihggfggffhggggfhhfggghgggggggggggggggg
fekdhjfdhgghhfhfhfhggffhhggghfffgggggggggggggggg
hjhijghghhfeghggghhfgggfhffhgggggggggggggggggggg
gfhfiigffhegighgfhgggfhfggggghfggggggggggggggggg
eekfijfdhhfhifhfgghggffghggggfefgggggggggggggggg
gegfhhffghfhhfghggfggffhggggghgggggggggggggggggg
efggghggggfhighgfgfhffgfghggghfggggggggggggggggg
gggffhgffffhhgggggghffggggggggfggggggggggggggggg
ghgjgeggghgffhgggghghhhghfggfffhgggggggggggggggg
hhhgggggggfggggghggfgggggfghgggggggggggggggggggg
feldgjedhfgiheffjfgfgfdihgghhfffgggggggggggggggg
eeifehffhghhhfgfhfgggfggghhghffggggggggggggggggg
ffjfjigehhggighggghggffghggghggggggggggggggggggg
degfbfghhekhffffhefgggfhfihfhfgggggggggggggggggg
ghgggfhhgfggghhggggggggggggggggggggggggggggggggg
ffhffhffgggggfgghfggggghggggggfggggggggggggggggg
fechddgifghhghghfgehgghgfhhfghghgggggggggggggggg
dfifehggigihhghfgeghffgfghhfhffggggggggggggggggg
hhjgihgfhggfffgfighfhhfhhfgggfgfgggggggggggggggg
ggfgggggegfgghggfhgfggggggfhghgghggggggggghggggg
ffpeokfailehkfighfkfhefgjfgggefhfhhgghhffgfggghg
kgbfegkigbejgfgfffckdfegeggfgihfgffifgfhghhgggfh
bfjihfehgjhegghgggheihighghggffhhhgfhgggfgfgghgf
eelfokddhkdfjfhggihehfggigghggfghhgfhgfgfgfgghgg
gfchdfgifeghegfgfgdhfgfhfgfgghgghgfgggfhghhgghfg
fdicfhfeffjhgggehfhfhhgifhhfgfgggggfgggfgfgggghg
eemeifffiijfgghejfidjigiggifgeggfhgfgghfgffghghf
fjghcfijgdhgeggfhefhfggfgggghggghgghggggfhhggggg
iejdhihbhgglkffggfhiedeghhhfhfghefggfhhfggghffhh
hhfghghhhfggfggfggfgfhfggggggghfggggggfggggggggg
hhggjigihgeehghgghfggggfgfghghgfhgghgffgfggghggg
igeiihighgdhigghehfieefehgfghhfggffhfgfhghhgggfh
dh4j5ahofblfbjggdecjfjhgchheehhgifghgefhgghghfgf
berdijdcjjihjfhekdiehfehighgiefhghgfghhffgfhgghf
ggnejiheihggigiejeighfgfighgieegghghfhgffggggggh

effhdffhgghgghghggfggfhgghggggfhgggggggggggggggg
ijhhngjfhhefhhigehiggggfhfgffghggggggggggggggggg
ffifhiefhhgfgfgghggfhgghggggggffgggggggggggggggg
cegfafghhejigggfgefhffggfihfhffggggggggggggggggg
effeafgigdkheggehefhghghehhfgfgfgggggggggggggggg
gfifihgeghehifgggghfgffghgghhggggggggggggggggggg
jhifkifeghdfgefgighehhehhefigghfgggggggggggggggg
eegfbfehgfihefffifffhhgifhhggfffgggggggggggggggg
igdhfffhegfgggeighfgggggggfhghhhgggggggggggggggg
hhhhkggfhiefgghggghfhhgghfggfggggggggggggggggggg
ghfggfhhgfggghhgggggggggggggfggggggggggggggggggg
fggeefhhheihffgeheggghfhfhhfgfhfgggggggggggggggg
hheigehhfgfgghghfhgggghfggggfgghgggggggggggggggg
ediefieeghghifgggfgggfggghgghgfggggggggggggggggg
gihhjgighgfghhhgfhhgffgfhggggggggggggggggggggggg
hfldllfchhegiegfhghfgfehhffhhggfgggggggggggggggg
hhdgcehifehhegffgffhfhggfggggghggggggggggggggggg
lkfilfigfgdffgfhgihfghfghefhfhiggggggggggggggggg
ffch9dfifeiiegehgfehfgghfhggggghgggggggggggggggg
iifghggggfggegfgggggghfhgffgfghfgggggggggggggggg
ghjfjhhfiggghfgfhfhfggeghggghfhfgggggggggggggggg
ljggohiefhcfhgghfiifggfghefhfhiggggggggggggggggg
feefcgfhffhhgffggffhggggfhgggggggggggggggggggggg
ggfhgfggggfhggghfgggggggggggfggggggggggggggggggg
ihignjhdgicgjghhfihgfeffiffhghgggggggggggggggggg
fhgggghghfhgghhgffghffgggggfgggggggggggggggggggg
felejkfchhfhjfhggghggefghggghgfggggggggggggggggg
ggfeegfhfehgfggghfgghhghfgggfggfgggggggggggggggg
ghhghgifhfhhgggfffhhfgfggggfgfhggggggggggggggggg
ffdheffhggghhgfifgehffggghggghghgggggggggggggggg
ffjgiifehifgifgggghggfgfhggghgfggggggggggggggggg
lkdijdiiegeeehghgihfhihggeghfhiggggggggggggggggg
ggbiaeejffhfdgehhfdgghghfgfhghhhhgggggfhggggggfg
ggfifeghggggfgfhghfgggggggggggghggggggggghgggggg
fgee8ffieckhdgefiffgghghehgggfgfgggggggggghggghg
khfhiekgggfhhhhgfggifggfgfhfghhhfgghfghfgggggfgg
jimioghdikdfhghgihiehgggjeghgfghfhggghhfggfggggg
ddigdhbfhijghgdhigfeggfhhhghigghgggfgggfgfghgfhf
gh8jbchmeeheejhhegdighifegggfihhigghgffhgggghgfg
feidchffhejihfffieghggehfhhfgfgfffggfghfggghgfhg
iichffhiefefdgggfhfgghhgfffhghgfhgghggfhghhfggfg
fgbjgfghdhcghhhjcifhfeieggehfifihggghgfighgfghfg
ghigggfhigiffggfiggfhhgggghggfgfgggggggfggghgghg
hjdhcdikfdhfcggfhffggiggffghgghfhgghggggghhggggg
fjajgegkfggcdihhdhfggiiffffgfihgiggghffhgghghggf
ll2jcbjmbdfdckgjbifigijedfegdjighfhigeghhgifhfgg
hdegcfffgghigfdhggfhggfhfhgfggggefggfghghggggfgg
jgjhqiidhjagjfigfihggfgfifggghfgggfgghfhghggghfh

ffighhffhhgghffghggfggfghgghhggggggggggggggggggg
ghgiifhghhgffhhgfghgghgggfgfffgggggggggggggggggg
hgghhgfffhffggfhghhfhggghffhggghgggggggggggggggg
gfgeghggggghhgggggfgffggghgghhgggggggggggggggggg
gfffggggfgfhhgghfhgggfggghggghgggggggggggggggggg
ghheefhhheigegheieggghghfghfgfgfgggggggggggggggg
hhifghgfgfgggghfhfhhgggggfgggfgggggggggggggggggg
hhfgfeghgfhfegfghggfhhghgggggghggggggggggggggggg
ggfgdfghffhgfggfhffhghhgfghggggggggggggggggggggg
ghihihgfhggfgggggghgggfghffggfgggggggggggggggggg
ffjgjigeihfhifggggggffeghggghggggggggggggggggggg
ghgghghghgggghhgfgghffgggggfgggggggggggggggggggg
hhghiggghhgffgggggggghgggfgggghggggggggggggggggg
gggdehggfehgffgfhfggggghfggggggfgggggggggggggggg
ggghgggghgghggfgggfgfgfggggggggggggggggggggggggg
hhfhgfhgfgfgghhgfghhgghfgfggfgghgggggggggggggggg
ggeffghhffghhhhgegfiffhffhgfghgggggggggggggggggg
fgghdfghhfigfggfhefhghggfghfgfgggggggggggggggggg
eeefcfgigfihgggfgfdhfghgfihfhhgggggggggggggggggg
ggggfgggffgggggggggggggggggggggggggggggggggggggg
hiifhhhfhfggfghfhfhgfgfhgfgggfgfgggggggggggggggg
ghfheehhgfhgehhfgfghghhgffhfffgggggggggggggggggg
hgfghgggfhfghhhhfhghgfhfggggghghgggggggggggggggg
ihgghggggggffggghgggghgggfgggghggggggggggggggggg
gijgjhhfiggfgghfhghfggfggfgggfgfgggggggggggggggg
fehffhfffgghhgggggggggggggggggfggggggggggggggggg
fgifgggghghfffgfifhehhfhgggggfgfgggggggggggggggg
gfhffhffffghgffghgggggfhgggggggggggggggggggggggg
fgdgdehigfhhfhhgfffhfghgfhhffggggggggggggggggggg
gggggghggggggggfggfgfggggggghggggggggggggggggggg
gghfgiffgggggggggggggfggggfgggfggggggggggggggggg
ggfgeeghgfhgeggfhfgghighfghfffgfgggggggggggggggg
gghghhfghhgfhggghggggggfhgghhgggggggggfggggggggg
ce8i6cemhemechegffcggjhhdihfghhfhfgggegghfhghfgf
jeqcoki9gickmehfigjggcfgjghgiffhehfgfihffgfgfhgh
hh7iacglfeiechfhfgehhjhgdggfehhfgfgggfghhghghfgg
dgfgdfdhhhkdegfghfheijghfgggffhfgghfgfhghfgghfhf
hfieegeffghgfeefkfheiighgghhgfggfggfgggggggggghg
egffdfgigeigfggfhffgghggfhhggggfhgggggfggggggggg
gfbf9feifdigefdhhgegghfhehghghhfgfgggfgghghggfgg
jj7idbhmeegcaighfhffijiheffgehhfhgghgffhgghfhgfg
dfjgjjhgihfgigjfffeheegfhgggihfgihghggfgfgggghfg
gelekiecgiggiffghhjeigfhhggggfggfggfgghfgffggghg
geefefffeghhggfhfhhghghhfhgffgggfggfgghghfgfgggg
demgljfcgkehkgigfgiggehfiggfgfeighgfghggfgfgfhgg
iidgffjhedfgeghfffgighhgefgfeggfggghggghgggfggfh
ji5i8cgnfcidbhehggchgjhgdgghfiifhfghgefhhghghffg
efihigffiiifghgggggfggghhggfgfghghgfgggfgffggggf

hgfgighgfhfghhhgfhgggghfggggghgggggggggggggggggg
ffggggfghhgggggggggggggggggggggggggggggggggggggg
fefedgghffhhgghfgffhgghgfhhfggfggggggggggggggggg
gggggggfgggggggggggggggggggggggggggggggggggggggg
gghgfhffhghgfffghfggggfhgggggfgggggggggggggggggg
fgghffgggggggggggggggggggggggggggggggggggggggggg
ghhgfgghgfgggggghggggggggggggggggggggggggggggggg
fegfdgggffhhgghfgffhgghgfhhfggfggggggggggggggggg
iighkghgfhefhhghfihfgggfhffhghhggggggggggggggggg
eegfdgghgfhhgghfgffhgghgfhhfggfggggggggggggggggg
gggghggghhggghhggggggggggggggggggggggggggggggggg
fgghggfghhgfggghgggggggggggggggggggggggggggggggg
ggggigggghfghhhgfhgggghfggggghgggggggggggggggggg
fgggfggggggggfgggfgggggggggggggggggggggggggggggg
ggfggfggggggghgggggggggggggggggggggggggggggggggg
ghggggghgggfgggghggggggggggggggggggggggggggggggg
fgigfhffhfhggffghfggggfhgggggfgggggggggggggggggg
fgggffghgfhgghgggggggggggggggggggggggggggggggggg
hhihkhheghffhhhgfhhggggfhffggggggggggggggggggggg
hhiffggggfhfeggfifhfhhghgfgggfgggggggggggggggggg
hhhhhffghhfffffhighehhfhhfghgghggggggggggggggggg
ghjfjiffhhffhggghhhfgffghffhhggfgggggggggggggggg
ghfigfghghgfghghfhgggghfggggggghgggggggggggggggg
fghgfgggggggghhfgggggghfggggggfggggggggggggggggg
ggggffghgggggggghggfggggggghhggggggggggggggggggg
fekehjfdhhghifgfhfhggffghggghffggggggggggggggggg
efegdfhhgfihfggffffhfgggfhgfgggggggggggggggggggg
ghhfgghghghgfhhfgfhggggggggfgfgggggggggggggggggg
ijhijggfhhfefgfhhhhfggfghefhgghggggggggggggggggg
hgifkigegheghghgghhfggfghffhgggfgggggggggggggggg
eeegceghffhhggggfffhgghgfhhfggfhgggggggggggggggg
ffiffhffhfhhgfffhfggggehgggggfgfgggggggggggggggg
fhghhghhfggfhhhgfhgggghfggggghgghggggggggggggggg
ihhglhgffieehhhhgihfhghfhffhghggghgggggggggggggg
ijfhggggfggfegfhgghfghgggffhfghggghggggggggggggg
efkfijgejgghifhfgfghfeeghggghfffggghgggggggggggg
gghfhifggffghfgghgfgggggggghghgfgggghggggggggggg
iiigmhieehdgihhgfiifgfgfiffhghggggggghgggggggggg
fghggghffgghhgggfghggfgggggggggggggggghggggggggg
ghffdgghffhgfggghfggggggfgggggggggggggghgggggggg
ggdieeghgghfegggfgfhghhgfggffggggggggggghggggggg
hhfjkfhggjdfhhhheigggghehffhghghggggggggghgggggg
edde8ffiedjiegffgeehghhheihfggfggggggggggghggggg
fhiighegjhhfgffhhfggggfghggggfggggggggggggghgggg
hhfhjfhhghfeghhgfhhghhhfgfggfggggggggggggggghggg
ggiglhhegieghghgehifgfgghffgggggggggggggggggghgg
iiidihhfefffgghfihiehggggfghgggfgggggggggggggghg
fegdehgggeghhfhfhffhgfggfhhgggffgggggggggggggggh
`;
const generatorAlphabet="0123456789abcdefghijklmnopqrstuv";
const generators=literalGenerators.trim().split(/\n\n/).map(block=>Array.from(block.replace(/\n/g,""),c=>generatorAlphabet.indexOf(c)-16));


function mul(A,B){const out=new Int32Array(2304);let ma=0,mb=0;for(const x of A)ma=Math.max(ma,Math.abs(x));for(const x of B)mb=Math.max(mb,Math.abs(x));if(ma*mb*48>2**31-1)throw "int32 overflow";for(let i=0;i<48;i++)for(let k=0;k<48;k++){const x=A[48*i+k];if(x)for(let j=0;j<48;j++)out[48*i+j]+=x*B[48*k+j];}return out;}

function classesFromGenerators(G0,gens,mul) {
 const ok=(b,x)=>{if(!b)throw new Error(x);};
 const n=48,N=n*n, id=Array.from({length:N},(_,i)=>+(i%(n+1)===0)), G=G0.flat();
 const transpose=A=>Array.from({length:N},(_,j)=>A[(j%n)*n+(j/n|0)]);
 ok(gens.length===6&&gens.every(g=>g.length===N&&g.every(Number.isInteger)),"six literal square catalogue matrices");
 for(const g of gens)ok(mul(mul(g,G),transpose(g)).every((x,j)=>x===G[j]),"generator isometry of G");
 function key(A) {
   for(let j=0;j<N;j++)ok(A[j]>=-32768&&A[j]<=32767,"signed 16-bit key bound");
   return String.fromCharCode(...Array.from(A,x=>x+32768));
 }
 const group=[id], pre=[], keys=new Map([[key(id),0]]), L=[], R=[];
 function push(A,i,t) {
   const s=key(A);let j=keys.get(s);
   if(j===undefined){j=group.length;ok(j<1200,"too many group elements");group.push(A);keys.set(s,j);pre[j]=[i,t];}
   return j;
 }
 for(let i=0;i<group.length;i++)R[i]=gens.map((g,t)=>push(mul(group[i],g),i,t));
 ok(group.length===1200,"full exact catalogue group order");
 ok(keys.has(key(id.map(x=>-x))),"-I in the group");
 // Left multiplication by a generator via right Cayley table and BFS word.
 L[0]=R[0].slice();
 for(let j=1;j<1200;j++){
   const [i,t]=pre[j];ok(i<j,"BFS predecessor");
   L[j]=gens.map((_,s)=>R[L[i][s]][t]);
 }
 const Rinv=Array.from({length:1200},()=>Array(6).fill(-1));
 for(let i=0;i<1200;i++)for(let t=0;t<6;t++){
   ok(Rinv[R[i][t]][t]===-1,"right multiplication invertible"); Rinv[R[i][t]][t]=i;
 }
 const done=new Set(),reps=[], tr=A=>A.reduce((h,x,i)=>h+(i%(n+1)===0?x:0),0);
 for(let i=0;i<1200;i++)if(!done.has(i)){
   const conj=[i];done.add(i);
   for(let j=0;j<conj.length;j++)for(let t=0;t<6;t++){
     const k=L[Rinv[conj[j]][t]][t];
     ok(tr(group[k])===tr(group[i]),"conjugacy trace");
     if(!done.has(k)){done.add(k);conj.push(k);}
   }
   let ord=0,A=id, sumTr=0;
   do{sumTr+=tr(A);A=mul(A,group[i]);ord++;ok(ord<=1200,"order");}while(!A.every((x,j)=>x===id[j]));
   ok(sumTr%ord===0,"integral rank of averaged projector");
   reps.push({i,ord,fix:sumTr/ord,size:conj.length,A:Array.from(group[i])});
 }
 ok(reps.length===42&&reps.reduce((h,x)=>h+x.size,0)===1200,"conjugacy partition");
 // Independent closure sanity: all six left transitions for the six positive-rank
 // representatives, plus identity, checked by direct matrix multiplication.
 for(const {i,fix} of reps)if(fix>0)for(let t=0;t<6;t++)
   ok(mul(gens[t],group[i]).every((v,j)=>v===group[L[i][t]][j]),"left table vs literal product");
 return reps;
}

function fixedBasis(A,ord,m) {
 const n=48, id=Array.from({length:n*n},(_,i)=>+(i%49===0)), S=new Int32Array(n*n);
 let M=id;for(let e=0;e<ord;e++){for(let i=0;i<n*n;i++)S[i]+=M[i];M=m(M,A);}
 if(!M.every((x,i)=>x===id[i]))throw "incorrect order";
 const rows=Array.from({length:n},(_,i)=>Array.from(S.slice(i*n,(i+1)*n),BigInt));
 const abs=x=>x<0n?-x:x;let rank=0;
 for(let j=0;j<n;j++){
   if(!rows.slice(rank).some(r=>r[j]!==0n))continue;
   for(;;){
     let a=-1;for(let i=rank;i<n;i++)if(rows[i][j]!==0n&&(a===-1||abs(rows[i][j])<abs(rows[a][j])))a=i;
     [rows[rank],rows[a]]=[rows[a],rows[rank]];
     const pivot=rows[rank][j];let remaining=false;
     for(let i=rank+1;i<n;i++)if(rows[i][j]!==0n){
       const q=rows[i][j]/pivot;for(let k=j;k<n;k++)rows[i][k]-=q*rows[rank][k];
       if(rows[i][j]!==0n)remaining=true;
     }
     if(!remaining)break;
   }
   if(rows[rank][j]<0n)rows[rank]=rows[rank].map(x=>-x);
   const p=rows[rank][j];for(let i=0;i<rank;i++){
     let q=rows[i][j]/p;if(rows[i][j]%p<0n)q--;
     if(q)for(let k=j;k<n;k++)rows[i][k]-=q*rows[rank][k];
   }
   rank++;
 }
 const B=rows.slice(0,rank), steps={};
 for(const p of [2,3,5])if(ord%p===0){
   const P=BigInt(p),mod=x=>((x%p)+p)%p;
   for(;;){
     const C=Array.from({length:n},(_,i)=>B.map(r=>mod(Number(r[i]%P))));
     const piv=[];for(let j=0;j<rank;j++){
       const ri=piv.length; let i=ri;while(i<n&&C[i][j]===0)i++;
       if(i===n)continue;
       [C[i],C[ri]]=[C[ri],C[i]];
       let a=1;while((a*C[ri][j])%p!==1)a++;
       for(let k=j;k<rank;k++)C[ri][k]=mod(a*C[ri][k]);
       for(let k=0;k<n;k++)if(k!==ri&&C[k][j]!==0){const a=C[k][j];for(let l=j;l<rank;l++)C[k][l]=mod(C[k][l]-a*C[ri][l]);}
       piv.push(j);
     }
     if(piv.length===rank)break;
     const j=Array.from({length:rank},(_,i)=>i).find(i=>!piv.includes(i));
     const c=Array(rank).fill(0);c[j]=1;for(let k=0;k<piv.length;k++)c[piv[k]]=mod(-C[k][j]);
     B[j]=Array.from({length:n},(_,k)=>{const z=B.reduce((s,r,i)=>s+BigInt(c[i])*r[k],0n);if(z%P)throw "saturation error";return z/P;});
     steps[p]=(steps[p]??0)+1; if(steps[p]>rank*2)throw "saturation bound";
   }
 }
 for(const b of B)for(let i=0;i<n;i++)if(b.reduce((h,x,j)=>h+x*BigInt(A[j*n+i]),0n)!==b[i])throw "fixed lattice basis check";
 return {B,steps};
}

function gram(B,G0){const G=G0.map(r=>r.map(BigInt)); const C=B.map(r=>G.map(g=>g.reduce((h,x,j)=>h+x*r[j],0n)));return C.map(r=>B.map(b=>b.reduce((h,x,j)=>h+x*r[j],0n)));}

function Elim(A) {
 const n=A.length,M=A.map(r=>r.slice()), D=[]; let prev=1n;
 for(let i=0;i<n;i++){
   const p=M[i][i]; if(p<=0n)throw "non-PD"; D.push(p);
   for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){
     const z=p*M[j][k]-M[j][i]*M[i][k];if(z%prev)throw "nonexact Bareiss";M[j][k]=z/prev;
   }
   prev=p;
 }
 return [M,D];
}

function reduceGram(H,Elim) {
 const n=H.length, A=H.map(r=>r.slice()), T=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 let k=1, it=0;
 const floorDiv=(a,b)=>a/b-(a%b<0n?1n:0n);
 const reduce=(i,j,q)=>{
   if(!q)return;const d=A[i][i]-2n*q*A[i][j]+q*q*A[j][j];
   for(let l=0;l<n;l++)if(l!==i)A[i][l]=A[l][i]=A[i][l]-q*A[j][l];
   A[i][i]=d; for(let l=0;l<n;l++)T[i][l]-=q*T[j][l];
 };
 const swap=(i,j)=>{[A[i],A[j]]=[A[j],A[i]]; for(const r of A)[r[i],r[j]]=[r[j],r[i]];[T[i],T[j]]=[T[j],T[i]];};
 // Precondition via straightforward exact row Gauss reductions and diagonal sorting.
 for(let pass=0;pass<40;pass++){
   let changed=false;
   for(let i=0;i<n;i++){let t=i;for(let j=i+1;j<n;j++)if(A[j][j]<A[t][t])t=j;
     if(t!==i){swap(i,t);changed=true;}
     for(let j=i+1;j<n;j++){
       const q=floorDiv(2n*A[i][j]+A[i][i],2n*A[i][i]);
       if(q&&(A[j][j]-2n*q*A[i][j]+q*q*A[i][i])<A[j][j]){reduce(j,i,q);changed=true;}
     }
   }
   if(!changed)break;
 }
 // Fraction-free 3/4-LLL.
 let E=Elim(A);
 while(k<n){
   if(++it>10000)throw "LLL iteration cap";
   for(let j=k-1;j>=0;j--){
     const [M,D]=E, p=D[j], q=floorDiv(2n*M[j][k]+p,2n*p);
     if(q){reduce(k,j,q);E=Elim(A);}
   }
   const [M,D]=E, prev2=k>1? D[k-2]:1n;
   if(4n*(D[k]*prev2+M[k-1][k]**2n)>=3n*D[k-1]**2n){k++;continue;}
   swap(k-1,k);E=Elim(A);k=Math.max(1,k-1);
 }
 return {A,T,it};
}

function enumShell(A,Elim,bound=8,cap=50_000_000) {
 const n=A.length,[M,D]=Elim(A);
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
 const lcm=(a,b)=>a/gcd(a,b)*b;
 const den=D.map((x,i)=>x*(D[i-1]??1n)), S=den.reduce(lcm,1n), weight=den.map(x=>S/x);
 const isqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}};
 const floorDiv=(a,b)=>a/b-(a%b<0n?1n:0n), ceilDiv=(a,b)=>-floorDiv(-a,b);
 const x=Array(n).fill(0n);const sums=Array(n).fill(0n);let visits=0;
 const counts=Array(bound+1).fill(0);
 function walk(i,R){
   if(++visits>cap)throw "enum cap reached";
   if(i<0){if(R%S!==0n)throw "nonintegral quadratic norm";const k=bound-Number(R/S);counts[k]++;return;}
   const t=sums[i], p=D[i], w=weight[i], h=isqrt(R/w);
   const l=ceilDiv(-h-t,p), u=floorDiv(h-t,p);
   for(let a=l;a<=u;a++){
     const z=p*a+t, R1=R-w*z*z;
     if(R1<0n)throw "broken integer interval";
     x[i]=a;
     if(a)for(let j=0;j<i;j++)sums[j]+=M[j][i]*a;
     walk(i-1,R1);
     if(a)for(let j=0;j<i;j++)sums[j]-=M[j][i]*a;
   }
 }
 walk(n-1,BigInt(bound)*S);
 return {counts,visits};
}

function alternateCount(A,cap=4000000) {
 const n=A.length;
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;};
 const rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];};
 const add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
 const sub=([a,b],[c,d])=>rat(a*d-b*c,b*d);
 const mul=([a,b],[c,d])=>rat(a*c,b*d);
 const div=([a,b],[c,d])=>rat(a*d,b*c);
 const R=A.map(row=>row.map(x=>[x,1n])), d=[], l=[];
 for(let i=0;i<n;i++){
   d[i]=R[i][i];l[i]=R[i].map(x=>div(x,d[i]));
   for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)R[j][k]=sub(R[j][k],mul(R[j][i],l[i][k]));
 }
 let z=0,t=0,nodes=0;const chosen=Array(n).fill(0n);
 const fdiv=(a,b)=>a/b-(a%b<0n?1n:0n);
 function go(i,remaining) {
   if(++nodes>cap)throw "alternate replay cap";
   if(i<0){ if(remaining[0]===0n)z++; if(remaining[0]===2n*remaining[1])t++;return;}
   let s=[0n,1n]; for(let j=i+1;j<n;j++)if(chosen[j])s=add(s,mul(l[i][j],[chosen[j],1n]));
   function tryOne(x){const q=add([x,1n],s), r=sub(remaining,mul(d[i],mul(q,q)));
     if(r[0]<0n)return false;
     chosen[i]=x;go(i-1,r);return true;}
   // Convexity makes each outward branch monotone from the two points bracketing -s.
   let k=fdiv(-s[0],s[1]);
   for(let j=k;tryOne(j);j--){}
   for(let j=k+1n;tryOne(j);j++){}
 }
 go(n-1,[8n,1n]);
 return {n6:t,n8:z,nodes};
}

function main() {
 const ok=(b,x)=>{if(!b)throw new Error(x);};
 const info=verify(Graw);  // includes the theta-series computation of the whole norm-eight shell
 const canonical=generators.map(A=>Array.from({length:48},(_,i)=>A.slice(48*i,48*(i+1)).join(" ")).join("\n")).join("\n\n")+"\n";
 const generatorSha256=sha256(canonical);
 ok(generatorSha256==="36d03b3a6afb8a8362e0d6952cb734c79f20f395056d52663fce96df9ff99e53","literal catalogue generator digest");
 const reps=classesFromGenerators(Graw,generators,mul);
 const expected=[[1,2,24,30,4096,98256],[6,5,16,4,2400,10800],[7,10,8,60,16,56],[9,10,8,60,16,56],[25,5,8,8,0,0],[340,5,8,8,0,0]];
 let numerator=BigInt(info.theta.coefficients[4]), fixedRankZeroSize=0;
 const positive=[];
 for(const C of reps)if(C.i!==0){
   if(!C.fix){fixedRankZeroSize+=C.size;continue;}
   const {B,steps}=fixedBasis(C.A,C.ord,mul);
   ok(B.length===C.fix,"basis rank vs averaged trace");
   const H=gram(B,Graw),{A,T}=reduceGram(H,Elim);
   const TB=T.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
   ok(gram(TB,Graw).every((r,j)=>r.every((x,k)=>x===A[j][k])),"literal changed basis identity");
   const det=Elim(H)[1].at(-1);
   ok(det===Elim(A)[1].at(-1),"unchanged determinant, unimodular row operations");
   if(C.fix===24){
     ok(A.every(r=>r.every(x=>x%2n===0n))&&det===2n**24n&&A.some((r,j)=>r[j]===6n),"half Gram is unimodular integral dimension 24 minimum 3");
   }
   const {counts,visits}=enumShell(A,Elim);
   if(C.fix<=16){
     const signed=A.map((r,i)=>r.map((q,j)=>((i+j)%2)?-q:q));
     const alt=alternateCount(signed);
     ok(alt.n6===counts[6]&&alt.n8===counts[8],"independent rational Schur enumeration");
   }
   const row=[C.i,C.ord,C.fix,C.size,counts[6],counts[8]];
   ok(row.every((x,j)=>x===expected[positive.length][j]),"fixed-shell census");
   numerator+=BigInt(C.size)*BigInt(counts[8]);
   positive.push({representativeBfsIndex:C.i,order:C.ord,rank:C.fix,classSize:C.size,fixedGramDet:String(det),saturationSteps:steps,kind:"oriented",fixed6:counts[6],fixed8:counts[8],enumNodes:visits});
 }
 ok(positive.length===6&&fixedRankZeroSize===1029,"complete class weights");
 ok(numerator===39010329600n&&numerator%1200n===0n,"Burnside numerator");
 const orbitCount=numerator/1200n;
 ok(orbitCount===32508608n,"exact oriented shell orbit count equals line orbit count, since -I lies in group");
 return {gramSha256:info.gramSha256,generatorSha256,groupOrder:1200,conjugacyClasses:42,fixedRankZeroSize,wholeNorm8Shell:info.theta.coefficients[4],positive,numerator:String(numerator),orbitCount:String(orbitCount)};
}

const result=main();
if(typeof console!=="undefined")console.log(JSON.stringify(result,null,2));
