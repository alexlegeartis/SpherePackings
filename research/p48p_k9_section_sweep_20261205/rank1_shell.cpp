#include<bits/stdc++.h>
using namespace std;
struct W{int8_t a[9];uint16_t l;};
int P[8][8]={
 {2,2,0,-4,0,-2,0,-2},{2,2,0,2,0,4,0,-2},{2,2,0,2,0,-2,0,4},{-4,2,0,2,0,-2,0,-2},{-1,-1,3,-1,3,1,3,1},{-1,-1,3,-1,-3,1,-3,1},{2,-4,0,2,0,-2,0,-2},{-1,-1,-3,-1,3,1,-3,1}};
int16_t H[21870];
int a[8], maxL;
vector<W> B;
inline int mod(int x,int n){x%=n;return x<0?x+n:x;}
void gen(int k,int p,int norm,int sum){
 if(norm>maxL)return;
 if(k==8){
   if(sum%4!=0)return;
   int rr[8]={};
   for(int j=0;j<8;j++){for(int z=0;z<8;z++)rr[j]+=P[j][z]*a[z];assert(rr[j]%4==0);}
   int r=mod(-rr[0]/4,3);
   int f=0;for(int z=7;z>0;z--){assert((rr[z]-rr[0])%12==0);f=3*f+mod((rr[z]-rr[0])/12,3);}f*=10;
   for(int j=-23+mod(r+23,3);j<=23;j+=3){int L=norm+2*j*j+2*H[f+mod(j,10)];if(L>maxL||L<360||L%120)continue;
     W s;s.l=L;for(int z=0;z<8;z++)s.a[z]=a[z];s.a[8]=j;B.push_back(s);}
   return;
 }
 for(int z=-12+p;z<=12;z+=2){a[k]=z;gen(k+1,p,norm+5*z*z,sum+z);}
}


bool membership(const array<int,9>& v) {
 if(v[8]%10)return false;
 const int k=v[8]/10;
 int p=-1,S=0;
 for(int j=0;j<8;j++){
   const int x=v[j]-k*P[0][j];
   if(x%3)return false;
   int t=x/3;
   if(p<0)p=mod(t,2);
   if(p!=mod(t,2))return false;
   S+=t;
 }
 return S%4==0;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;for(auto &h:H)cin>>h;assert(cin&&H[0]==0);
 maxL=720;
 gen(0,0,0,0);gen(0,1,0,0);
 cerr<<"rank-one witness bank "<<B.size()<<endl;
 ifstream data(argv[1]);int w,id;
 while(data>>w>>id){
   array<int,9> V;for(auto &x:V)data>>x;assert(data&&membership(V));
   int n=0;
   for(int j=0;j<9;j++)n+=(j<8?5:2)*V[j]*V[j];
   assert(n==60*w&&22<=w&&w<=52);
   if(all_of(V.begin(),V.end(),[](int v){return v%2==0;})){
     auto t=V;for(auto& x:t)x/=2;assert(!membership(t)); // no divisor >=3 at min 6
   }
   cout<<w<<" "<<id;for(int x:V)cout<<" "<<x;
   for(int j=0;j<9;j++)V[j]*=(j<8?5:2);
   vector<int> h(w/2+1,6*w);
   for(const auto &b:B){
     int q=0;for(int j=0;j<9;j++)q+=b.a[j]*V[j];
     assert(q%60==0);q=abs(q/60);int r=q%w;r=min(r,w-r);
     h[r]=min(h[r],(b.l/60)*w-q*q);
   }
   h[0]=6*w;for(int x:h)cout<<" "<<x;cout<<"\n";
 }
}
