
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <string>
#include <functional>
using namespace std;
constexpr int N=28, B=32;
using I=__int128_t; constexpr I S=I(1)<<32, CUBE=S*S*S, pad=CUBE/1024;
struct Half {
 int64_t D[N], U[N][N]; int G[N][N], f[N], K[N]; uint32_t other[N];
 bool read(){
  for(auto &d:D) if(!(cin>>d))return false;
  for(auto &r:U)for(auto &d:r)cin>>d; for(auto &k:K)cin>>k;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)cin>>G[i][j];
  for(int i=0;i<N;i++)cin>>other[i];for(int i=0;i<N;i++)cin>>f[i];return bool(cin);
 }
 int len(const int* z)const{
  int q=0;for(int i=0;i<N;i++)if(z[i]){q+=z[i]*z[i]*G[i][i];for(int j=0;j<i;j++)if(z[j])q+=2*z[i]*z[j]*G[i][j];}return q;
 }
 int line(const int* z)const{int q=0;for(int i=0;i<N;i++)q+=f[i]*z[i];return (q%29+29)%29;}
 uint32_t req(const int *z)const {uint32_t a=0;for(int i=0;i<N;i++)if(z[i]&1)a^=other[i];return a;}
};
uint64_t gnodes=0, lowcnt=0, joins=0; bool found=false;
template<bool EVEN,class Fn>
struct DFS{
 const Half &a; const uint32_t mask; Fn &call; int64_t c[N]={}; int Z[N]={};
 DFS(const Half& a,uint32_t mask,Fn& f):a(a),mask(mask),call(f){}
 void search(int i,I rem,bool assigned){
  gnodes++;
  if(i<0){call(Z);return;}
  const int64_t cen=c[i];
  const I lim=rem/a.D[i];
  int64_t rad=(int64_t)sqrt((long double)lim);
  while(I(rad)*rad>lim) --rad;
  while(I(rad+1)*(rad+1)<=lim) ++rad;
  auto floorS=[](int64_t x){return x>=0 ? x/(int64_t)S : -((-x+(int64_t)S-1)/(int64_t)S);};
  int lo=max(assigned?-a.K[i]:0,int(-floorS(rad-cen)));
  int hi=min(a.K[i],int(floorS(cen+rad)));
  if constexpr(EVEN) if((lo&1)!=int((mask>>i)&1))++lo;
  for(int z=lo;z<=hi;z+=EVEN?2:1){
   const I w=I(z)*S-cen,r=rem-I(a.D[i])*w*w;
   if(r<0)continue;
   Z[i]=z;
   if(z)for(int j=0;j<i;j++)c[j]-=a.U[j][i]*z;
   search(i-1,r,assigned||z!=0);
   if(z)for(int j=0;j<i;j++)c[j]+=a.U[j][i]*z;
   if(found) return;
  }
  Z[i]=0;
 }
};
void emit(const int *x){for(int i=0;i<N;i++)cout<<" "<<x[i];cout<<endl;}
void run(const Half &a,const Half &b,int s,int q){
 gnodes=lowcnt=joins=0;
 if(q==0){
   auto outer=[&](const int *x){
    if(a.len(x)>6||a.len(x)==0)return;
    if(a.len(x)<6){found=true;cout<<"HIT SHORT "<<s;emit(x);return;}lowcnt++;
    if(a.line(x)==0){found=true; cout<<"HIT PURE "<<s; emit(x);}
   };DFS<false,decltype(outer)> o(a,0,outer);o.search(N-1,6*CUBE+pad,false);
 }else{
   auto outer=[&](const int *x){
    if(a.len(x)!=q)return;lowcnt++;
    const uint32_t h=a.req(x); const int f=a.line(x), r=24-q;
    auto inner=[&](const int*y){
      if(b.len(y)!=r) return;
      joins++;
      if((f+b.line(y))%29==0){
       found=true;cout<<"HIT MIX "<<s<<" "<<q<<" ";emit(x);emit(y);
      }
    };DFS<true,decltype(inner)> v(b,h,inner);v.search(N-1,r*CUBE+pad,true);
   };DFS<false,decltype(outer)> o(a,0,outer);o.search(N-1,q*CUBE+pad,false);
 }
 if(!found)cout<<"COMPLETE "<<s<<" "<<q<<" nodes "<<gnodes<<" low "<<lowcnt<<" matches "<<joins<<endl;
}
int main(int argc,char**argv){
 Half H[2];if(!H[0].read()||!H[1].read())return 2;
 for(int q:{0,6,8,10,12})for(int s=0;s<2;s++){
  if(s==1&&q==12)continue;
  if(argc>1&&q!=atoi(argv[1]))continue;
  run(H[s],H[1-s],s,q);
  if(found)return 1;
 }
}

