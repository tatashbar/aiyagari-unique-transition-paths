#include "proposal.hpp"
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Assertions and strict arithmetic required"
#endif
using namespace std;
using namespace Proposal;
using D=long double;
constexpr D Rl=1.0373476752L,Rh=1.0373476780L;
constexpr D scale=(1+3*(Rh-1.03733L))/(1+3*(Rl-1.03733L));
constexpr int T=700,H=5300;
constexpr D eps=4e-11L;
struct Pt{double x,m;};
using Law=array<vector<Pt>,2>;
V mesh;
Pol stat[4];Law base[2];
D mean(const Law& l){D t=0;for(auto &p:l)for(auto z:p)t+=D(z.x)*z.m;return t;}
void meshgrid(int n){
 mesh.clear();for(int j=0;j<=n;j++){
   double x=expm1(log(101.)*j/n);if(j==n)x=100;
   assert((j==0?x==0:x>mesh.back()+1e-6)&&x<=100);mesh.push_back(x);
 }
}
Law push(const Law& law,const Pol& rule,bool upper,double r,double w,double factor=1){
 static vector<D> mass[2],mom[2];static vector<unsigned> cnt[2];
 int n=mesh.size();Law out;
 for(int i=0;i<2;i++){
  int k=1,j=1;
  mass[i].assign(n,0);mom[i].assign(n,0);cnt[i].assign(n,0);
  D ps=0;
  for(auto z:law[i]){
   double x=z.x*factor;assert(x<=rule.x.back());
   while(x>rule.x[k])k++;
   assert(x>=rule.x[k-1]);
   double c=rule.c[i][k]+(x-rule.x[k])*(rule.c[i][k]-rule.c[i][k-1])/(rule.x[k]-rule.x[k-1]);
   double b=max(0.,r*x+w*(.8+.4*i)-c);
   while(j<n&&b>mesh[j])j++;
   assert(j<n);
   while(j>1&&b<mesh[j-1])j--;
   assert(z.m>=1e-30);ps+=z.m;
   if(upper){
    double f=(b-mesh[j-1])/(mesh[j]-mesh[j-1]);assert(0<=f&&f<=1);
    mass[i][j-1]+=z.m*(1-f);mass[i][j]+=z.m*f;cnt[i][j-1]++;cnt[i][j]++;
   }else{
    int t=j-(2*b<mesh[j]+mesh[j-1]);mass[i][t]+=z.m;mom[i][t]+=z.m*b;cnt[i][t]++;
   }
  }
  assert(ps<.51L);
 }
 for(int i=0;i<2;i++){
  out[i].reserve(n);
  for(int j=0;j<n;j++){
   assert(cnt[i][j]<10000);
   D m=.9L*mass[i][j]+.1L*mass[1-i][j];
   if(m>1e-29L){
    double x=upper?mesh[j]:double((.9L*mom[i][j]+.1L*mom[1-i][j])/m);
    out[i].push_back({x,double(m)});
   }
  }
 }
 return out;
}
void env(){
 static_assert(numeric_limits<double>::digits==53&&numeric_limits<D>::digits>=64);
 assert(fegetround()==FE_TONEAREST);
}
