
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
constexpr double pad=0x1p-16;
struct Half {
 double D[N], U[N][N]; int G[N][N], f[N]; uint32_t other[N];
 bool read(){
  long long d;
  for(int i=0;i<N;i++){if(!(cin>>d)) return false; D[i]=ldexp(double(d),-40);}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){cin>>d;U[i][j]=ldexp(double(d),-40);}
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
 const Half &a; const uint32_t mask; Fn &call; double c[N]={}; int Z[N]={};
 DFS(const Half& a,uint32_t mask,Fn& f):a(a),mask(mask),call(f){}
 void search(int i,double rem,bool assigned){
  gnodes++;
  if(i<0){call(Z);return;}
  const double cen=c[i], rad=sqrt(rem/a.D[i]); int lo,hi,p=0;
  if constexpr(EVEN){
   p=(mask>>i)&1u;
   lo=max((-B-p)/2,(int)ceil((cen-rad-p)*0.5-1e-8));
   hi=min((B-p)/2,(int)floor((cen+rad-p)*0.5+1e-8));
  }else{
   lo=max(assigned?-B:0,(int)ceil(cen-rad-1e-8));hi=min(B,(int)floor(cen+rad+1e-8));
  }
  for(int q=lo;q<=hi;q++){
   int z=EVEN?(2*q+p):q;const double w=z-cen,r=rem-a.D[i]*w*w;
   if(r< -1e-9)continue;
   Z[i]=z;
   if(z)for(int j=0;j<i;j++)c[j]-=a.U[j][i]*z;
   search(i-1,max(0.,r),assigned||z!=0);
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
    if(a.len(x)!=6)return;lowcnt++;
    if(a.line(x)==0){found=true; cout<<"HIT PURE "<<s; emit(x);}
   };DFS<false,decltype(outer)> o(a,0,outer);o.search(N-1,6+pad,false);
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
    };DFS<true,decltype(inner)> v(b,h,inner);v.search(N-1,r+pad,true);
   };DFS<false,decltype(outer)> o(a,0,outer);o.search(N-1,q+pad,false);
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
