#include<bits/stdc++.h>
using namespace std;
int P[8][8]={
 {2,2,0,-4,0,-2,0,-2},{2,2,0,2,0,4,0,-2},{2,2,0,2,0,-2,0,4},{-4,2,0,2,0,-2,0,-2},{-1,-1,3,-1,3,1,3,1},{-1,-1,3,-1,-3,1,-3,1},{2,-4,0,2,0,-2,0,-2},{-1,-1,-3,-1,3,1,-3,1}};
int16_t H[21870];

inline int mod(int x,int n){x%=n;return x<0?x+n:x;}
int w,a[9],v[9],J[9],r,targ,ind[9],weight[9],shift[9],nm,hc;
int64_t best, ns;
vector<pair<int64_t,int>> allowed[9];
void check(int kk){
 ++ns;
 if(accumulate(a,a+8,0)%4)return;
 int rr[8]={};
 for(int j=0;j<8;j++){for(int z=0;z<8;z++)rr[j]+=P[j][z]*a[z];assert(rr[j]%4==0);}
 if((rr[0]/4+a[8])%3)return;
 int f=0;for(int z=7;z>0;z--){assert((rr[z]-rr[0])%12==0);f=3*f+mod((rr[z]-rr[0])/12,3);}f=10*f+mod(a[8],10);
 int64_t hn=2*H[f];
 best=min(best,kk+hn*w*w);
}
void dfs(int i,int q,int64_t cost,int p) {
 if(i==8){
   if(q%weight[8])return;
   const int x=q/weight[8],j=ind[8];
   if(j<8&&mod(x,2)!=p)return;
   const int d=w*x-shift[8];
   const int64_t h=cost+(j==8?2:5)*d*d;
   if(h>=best)return;
   assert(h<INT32_MAX);a[j]=x;check((int)h);return;
 }
 const int d=ind[i],m=weight[i];
 for(auto [z,x]:allowed[i]){
   if(cost+z>=best)break;
   a[d]=x;dfs(i+1,q-m*x,cost+z,p);
 }
}
int get(int r,int orig){
 int64_t cap=int64_t(orig)*60*w;
 best=cap;ns=0;
 for(int i=0;i<9;i++){
   const int j=ind[i];
   weight[i]=v[j]*(j==8?2:5);
   shift[i]=r*v[j];
 }
 for(int p=0;p<2;p++){
   for(int i=0;i<8;i++){
     auto &S=allowed[i];S.clear();
     const int j=ind[i],m=j==8?2:5;
     const int k=j==8?1:2;
     const int y=shift[i]/w;
     for(int x=y-15+mod((j==8?0:p)-y+15,k);x<=y+15;x+=k){
       const int d=w*x-shift[i];int64_t z=m*d*d;if(z<best)S.emplace_back(z,x);
     }
     sort(S.begin(),S.end());
   }
   dfs(0,60*r,0,p);
 }
 assert(best%(60*w)==0);
 return best/(60*w);
}
int main(int argc,char**argv){
 if(argc!=2)return 2; for(auto &h:H)cin>>h;assert(cin&&H[0]==0);
 ifstream ff(argv[1]);int id,n;
 while(ff>>w>>id>>n){
   for(int &x:v)ff>>x;
   iota(ind,ind+9,0);
   stable_sort(ind,ind+9,[](int i,int j){return abs(v[i])*(i==8?2:5)<abs(v[j])*(j==8?2:5);});
   cout<<w<<" "<<id;for(int x:v)cout<<" "<<x;
   for(int i=0;i<n;i++){
     int r,h;
     ff>>r>>h;
     auto c=get(r,h);
     cout<<" "<<r<<" "<<c;
   }
   cout<<endl;
 }
}
