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
   for(int j=-23+mod(r+23,3);j<=23;j+=3){int L=norm+2*j*j+2*H[f+mod(j,10)];if(L>maxL)continue;
     W s;s.l=L;for(int z=0;z<8;z++)s.a[z]=a[z];s.a[8]=j;B.push_back(s);}
   return;
 }
 for(int z=-14+p;z<=14;z+=2){a[k]=z;gen(k+1,p,norm+5*z*z,sum+z);}
}
struct Hash{ size_t operator()(__uint128_t k) const {return ((size_t)(k>>64)*11400714819323198485ull)^(size_t)k;} };
string str(__uint128_t k){string s;do{s+=(char)('0'+k%10);k/=10;}while(k);reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){
 if(argc!=2)return 2;for(auto &h:H) cin>>h;assert(cin&&H[0]==0);
 maxL=R==4?840:360+90*R;
 gen(0,0,0,0);gen(0,1,0,0);
 bool any=false;cerr<<"bank "<<B.size()<<endl;

 ifstream dd(argv[1]);int id,D;
 while(dd>>id>>D){
  int A[R][9],C[R][R],M[R][9], cap=360;assert(D>0);
  for(int i=0;i<R;i++){for(int j=0;j<9;j++){dd>>A[i][j];M[i][j]=A[i][j]*(j==8?2:5);}int nm=0;for(int j=0;j<9;j++)nm+=A[i][j]*M[i][j];cap+=nm/4;}
  for(auto &r:C)for(int &x:r)dd>>x;
  assert(dd);
  for(int i=0;i<R;i++){
    assert(A[i][8]%10==0);
    int h=A[i][8]/10,s=0,p=-1;
    for(int j=0;j<8;j++){
      int x=A[i][j]-h*P[0][j];
      assert(x%3==0);x/=3;
      if(p<0)p=mod(x,2);
      assert(mod(x,2)==p);s+=x;
    }
    assert(s%4==0);
    for(int j=0;j<R;j++){
      int ip=0;
      for(int k=0;k<R;k++){
        int mm=0;for(int z=0;z<9;z++)mm+=A[i][z]*M[k][z];
        assert(mm%60==0);ip+=mm/60*C[k][j];
      }
      assert(ip==(i==j?D:0));
    }
  }

  // 6+sum norms/4. The enumeration includes all such representatives.
  assert(cap<=maxL);
  unordered_map<__uint128_t,int,Hash> best;
  const int floor=360*D;
  for(const W& w:B){
    if(w.l>cap)continue;
    int x[R]={};for(int i=0;i<R;i++){for(int k=0;k<9;k++)x[i]+=M[i][k]*w.a[k];assert(x[i]%60==0);x[i]/=60;}
    int q[R]={};
    for(int i=0;i<R;i++)for(int j=0;j<R;j++)q[i]+=C[i][j]*x[j];
    int sc=D*w.l;for(int z=0;z<R;z++)sc-=60*q[z]*x[z];
    if(sc>floor)continue;
    __uint128_t k=0;for(int j=0;j<R;j++)k=D*k+mod(q[j],D);
    auto [p,newk]=best.try_emplace(k,sc);if(!newk)p->second=min(p->second,sc);
  }
  cout<<id<<" "<<D<<" "<<best.size();for(auto [k,v]:best)cout<<" "<<str(k)<<" "<<v;cout<<endl;
 }
}
