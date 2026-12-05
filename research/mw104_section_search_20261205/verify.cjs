"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const p=53,q=p*p,d=18,e=27;
const rd=x=>(x%p+p)%p;
const X=new Uint16Array(q*q),Z=new Uint16Array(q*q),Neg=new Uint16Array(q),Iv=new Uint16Array(q),Con=new Uint16Array(q);
for(let x=0;x<q;x++){
 const a=x%p,b=x/p|0;
 Neg[x]=rd(-a)+p*rd(-b);Con[x]=a+p*rd(-b);
 for(let y=0;y<q;y++){const c=y%p,f=y/p|0;X[x*q+y]=rd(a*c+2*b*f)+p*rd(a*f+b*c);Z[x*q+y]=rd(a+c)+p*rd(b+f);if(X[x*q+y]===1)Iv[x]=y;}
}
const add=(a,b)=>Z[a*q+b],mul=(a,b)=>X[a*q+b],neg=a=>Neg[a],sub=(a,b)=>add(a,neg(b)),conj=a=>Con[a];
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
const diff=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>sub(a[i]||0,b[i]||0)));
function powL(a,k){
 let z=[1];while(k--){
   let t=Array(z.length+1).fill(0);
   for(let i=0;i<z.length;i++){t[i]=add(t[i],mul(a[0],z[i]));t[i+1]=add(t[i+1],mul(a[1],z[i]));}
   z=t;
 }return trim(z);
}
function gcd(a,b){
 while(b.length){
   const m=b.length-1,v=Iv[b[m]],r=a.slice();
   while(r.length>=b.length){
     const u=r.length-1-m,z=mul(v,r.at(-1));
     for(let j=0;j<=m;j++)r[u+j]=sub(r[u+j],mul(z,b[j]));
     trim(r);
   }a=b;b=r;
 }
 return a.length-1;
}
const prep=([a,b,c,f])=>[powL([b,a],d).map(neg),powL([f,c],e)];
function height([a,b],[c,f]){
 const x=diff(a,c),y=diff(b,f);
 if(!x.length){if(!y.length)return d;if(!diff(b,f.map(neg)).length)return -d;}
 return d/2-Math.min(x.length?d+1-x.length:99,y.length?e+1-y.length:99)-gcd(x,y);
}

const n=104, dat=JSON.parse(fs.readFileSync(path.join(__dirname,"data.json")));
const {unitaries: U, basis_indices: inds}=dat;
assert.equal(U.length,240);
assert.equal(new Set(inds).size,n);
const pts=U.map(row=>{
    assert(row.length===4 && row.every(x=>Number.isInteger(x)&&0<=x&&x<q));
    const [a,b,c,f]=row, norm=x=>mul(x,conj(x));
    assert.equal(add(norm(a),norm(b)),1);
    assert.equal(add(norm(c),norm(f)),1);
    assert.equal(add(mul(a,conj(c)),mul(b,conj(f))),0);
    const [x,y]=prep(row);
    function poly(a,b) {
        const c=Array(a.length+b.length-1).fill(0);
        for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));
        return trim(c);
    }
    const base=Array(55).fill(0);base[0]=1;base[54]=1;
    assert.equal(diff(diff(poly(y,y),poly(poly(x,x),x)),base).length,0);
    return [x,y];
});
const gram = dat.gram.map(r=>r.map(BigInt));
const dual = dat.scaled_dual_gram.map(r=>r.map(BigInt));
const Y=dat.section_coordinates.map(r=>r.map(BigInt));
assert(gram.length===n && dual.length===n && Y.length===U.length);
for(const A of [gram,dual,Y])assert(A.every(r=>r.length===n));
for(let i=0;i<n;i++){
    assert(gram[i][i]%2n===0n);
    for(let j=0;j<n;j++){assert.equal(gram[i][j],gram[j][i]);assert.equal(dual[i][j],dual[j][i]);}
}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const tr=A=>A[0].map((x,i)=>A.map(r=>r[i]));
const mat=(A,B)=>{const C=tr(B);return A.map(r=>C.map(s=>dot(r,s)));};
const id=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
function eq(a,b){assert.equal(a.length,b.length);for(let i=0;i<a.length;i++)for(let j=0;j<a[i].length;j++)assert.equal(a[i][j],b[i][j]);}
function det(A,positive=false) {
    const m=A.length,B=A.map(r=>r.slice());let h=1n,sgn=1n;
    for(let i=0;i<m-1;i++){
        if(B[i][i]===0n){
            assert(!positive);
            const k=B.findIndex((r,j)=>j>i&&r[i]!==0n);
            if(k<0)return 0n;
            [B[i],B[k]]=[B[k],B[i]];sgn=-sgn;
        }
        const v=B[i][i];if(positive)assert(v>0n);
        for(let j=i+1;j<m;j++)for(let k=i+1;k<m;k++){
            const t=v*B[j][k]-B[j][i]*B[i][k];assert(t%h===0n);B[j][k]=t/h;
        }
        h=v;
    }
    if(positive)assert(B[m-1][m-1]>0n);
    return sgn*B[m-1][m-1];
}
const detL=det(gram,true);
assert.equal(detL,53n**16n);
eq(mat(gram,dual),id.map(r=>r.map(x=>53n*x)));

const YY=mat(Y,gram);
for(let i=0;i<U.length;i++)for(let j=0;j<=i;j++)
    assert.equal(dot(YY[i],Y[j]),BigInt(height(pts[i],pts[j])));

function mod(a,m){const v=a%m;return v<0n?v+m:v;}
function egcd(a,b){
    let x=1n,y=0n,u=0n,v=1n;
    while(b){
        const q=a/b;
        [a,b]=[b,a%b];[x,u]=[u,x-q*u];[y,v]=[v,y-q*v];
    }
    return [a,x,y];
}
// The selected basis determinant D shows that the row module contains D Z^n.
// Peel off the last coordinate. The extra rows D e_i make modular reduction
// of remaining coordinates legitimate after every Euclidean row operation.
const D0=det(inds.map(i=>Y[i]));
const D=D0<0n?-D0:D0;
assert(D>0n);
const work=Y.map(r=>r.map(x=>mod(x,D)));
for(let k=n-1;k>=0;k--){
    let v=Array(k+1).fill(0n);v[k]=D;
    for(const r of work){
        if(!r[k])continue;
        if(r[k]%v[k]===0n){
            const a=r[k]/v[k];
            for(let j=0;j<k;j++)r[j]=mod(r[j]-a*v[j],D);
        }else{
            const [g,a,b]=egcd(v[k],r[k]),c=v[k]/g,f=r[k]/g;
            for(let j=0;j<k;j++){
                const vj=v[j],rj=r[j];
                v[j]=mod(a*vj+b*rj,D);r[j]=mod(c*rj-f*vj,D);
            }
            v[k]=g;
        }
        r[k]=0n;
    }
    assert.equal(v[k],1n);
}

const act={};
for(const name of ["S","F"]){
    const M=dat.isometries[name].map(r=>r.map(BigInt)), C=inds.map(i=>Y[i]);
    eq(mat(M,M),id);
    eq(mat(mat(M,gram),tr(M)),gram);
    const Cstar=mat(mat(C,M),gram);
    for(let i=0;i<n;i++){
        const [a,b,c,f]=U[inds[i]];
        const moved=prep(name==="S"?[a,b,c,f].map(conj):[neg(a),b,neg(c),f]);
        for(let j=0;j<n;j++)assert.equal(dot(Cstar[i],C[j]),BigInt(height(moved,pts[inds[j]])));
    }
    act[name]=M;
}
const SF=mat(act.S,act.F);
eq(SF,mat(act.F,act.S));
for (const M of [act.S,act.F,SF])assert.equal(M.reduce((s,r,i)=>s+r[i],0n),0n);

const gcdInt=(a,b)=>egcd(a<0n?-a:a,b<0n?-b:b)[0];
function fraction(a,b){assert(b>0n);const d=gcdInt(a,b);return [a/d,b/d];}
const text=([a,b])=>b===1n?a.toString():a+"/"+b;
function pairingIndex(rows) {
    const X=tr(rows);
    for(let j=0;j<rows.length;j++){
        const i=X.findIndex((r,k)=>k>=j&&r[j]!==0n);
        assert(i>=0);[X[i],X[j]]=[X[j],X[i]];
        for(let k=j+1;k<X.length;k++)while(X[k][j]){
            const q=X[j][j]/X[k][j];
            X[j]=X[j].map((a,l)=>a-q*X[k][l]);
            [X[j],X[k]]=[X[k],X[j]];
        }
        if(X[j][j]<0n)X[j]=X[j].map(x=>-x);
    }
    return rows.reduce((a,r,j)=>a*X[j][j],1n);
}
const rows=[];
for(const [dim,N] of Object.entries(dat.sections)){
    const nn=BigInt(dim),k=N.length;
    assert(nn+BigInt(k)===104n);
    const B=N.map(r=>r.map(BigInt));
    assert(B.every(r=>r.length===n));
    const H=mat(mat(B,dual),tr(B)),dH=det(H,true),ipi=pairingIndex(B);
    const effective=fraction(dH,53n**BigInt(k)*ipi**2n);
    const dL=fraction(detL*effective[0],effective[1]);
    assert(dL[1]===1n);
    // MW92 baseline followed by the four named reduced vertical Grams.
    const dPrev=[1n,4n,12n,32n,64n][Number(dim)-92];
    const record=[4n**nn,47n**14n*dPrev];
    const gate=fraction(9n**nn*record[1],2n**nn*detL*record[0]);
    const score=fraction(9n**nn,2n**nn*dL[0]); // (18/4)^n / det(S)
    const ratio=fraction(score[0]*record[1],score[1]*record[0]);
    assert(ratio[0]<ratio[1]);
    // It suffices to find one of the source vectors with all pairings zero
    // to know minimum 18 exactly. Absence from the 240 vectors is not a proof otherwise.
    const which=Y.findIndex(r=>B.every(b=>dot(b,r)===0n));
    rows.push({dimension:Number(dim),minSquaredAtLeast:18,attainingSourceIndex:which<0?null:which,
        normalGramDenominator:53,normalGramNumerator:H.map(r=>r.map(String)),
        pairingIndex:String(ipi),effectiveNormalDeterminant:text(effective),
        normalDeterminantThresholdAtMin18:text(gate),detGram:text(dL),centerDensitySquared:text(score),
        squaredRatioToCurrent:text(ratio),approximateRatioToCurrent:Math.sqrt(Number(ratio[0])/Number(ratio[1]))});
}
console.log(JSON.stringify({parentRank:n,parentDeterminant:String(detL),
    checkedPolynomialSections:U.length,unorderedPairingsChecked:U.length*(U.length-1)/2,
    dualLevel:53,commutingInvolutionsJointRanks:[26,26,26,26],sections:rows,
    recordImprovement:false,pass:true},null,2));
