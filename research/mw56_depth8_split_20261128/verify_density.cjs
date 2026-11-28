#!/usr/bin/env node

function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;}
function add(u,v){let a=u[0]*v[1]+v[0]*u[1],b=u[1]*v[1],d=gcd(a,b);return [a/d,b/d];}
function scale(u,k){return [u[0]*k,u[1]];}
function arct(q,k){let s=[0n,1n];for(let j=0;j<k;j++)s=add(s,[j%2?-1n:1n,BigInt(2*j+1)*q**BigInt(2*j+1)]);return s;}
const pl=add(scale(arct(5n,30),16n),scale(arct(239n,31),-4n));
const pu=add(scale(arct(5n,31),16n),scale(arct(239n,30),-4n));
function root(a){if(a===0n)return a;let b=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){let c=(b+a/b)>>1n;if(c>=b)return b;b=c;}}
function sq(n,d,p){
 let k=BigInt(n>>1),v=1n,w=1n;
 if(n%2){v=2n**(k+1n);for(let i=1;i<=n;i+=2)w*=BigInt(i);}
 else for(let i=1n;i<=k;i++)w*=i;
 return [p[0]**(2n*k)*v*v*5n**BigInt(n),p[1]**(2n*k)*w*w*2n**BigInt(n)*BigInt(d)*29n**8n];
}
function bound(n,d,s,upper=false){const [a,b]=sq(n,d,upper?pu:pl);return root((a*10n**BigInt(2*s))/b)+(upper?1n:0n);}
const r=[[57,2],[58,3],[59,4]].map(([n,d])=>[n,d,bound(n,d,28).toString(),bound(n,d,28,true).toString()]);

console.log(JSON.stringify(r));
