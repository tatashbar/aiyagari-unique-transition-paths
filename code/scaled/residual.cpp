// Enclose consumption using monotonicity of c(m)-.04m.
#include <iostream>
#include <vector>
#include <algorithm>
#include <cassert>
#include <array>
using namespace std;
using N=long long;
using W=__int128;
constexpr N P=100000000;
using Vec=vector<N>;
using Pair=array<Vec,2>;
N divi(W p,W q,bool up){
 assert(q>0 && p>=0 && p<=W(10000*P)*q);
 return (p+(up?q-1:0))/q;
}
struct Price {N r,w;};
Vec assets;
Pair bound(vector<Price>& z,bool up){
 Pair v,q;
 N cap[2]={3*P,3*P};
 for(auto& a:v)for(N b:assets)a.push_back((up?3*P:P/2)+divi(W(z.back().r)*b,25*P,up));
 for(int t=int(z.size())-2;t>=0;--t){
  N R=z[t+1].r,r=z[t].r;
  N top[2];
  for(int i=0;i<=1;i++){
   N inc=divi((4+2*i)*z[t].w,5,up);
   top[i]=divi(inc,25,true)+divi(W(P)*(9*cap[i]+cap[1-i]),10*R,true);
   auto &u=q[i];u.clear();
   int j=0,n=int(assets.size());
   N ml=0,dl=0,m=0,d=0;
   for(N b:assets){
    N cash=inc+divi(W(r)*b,P,up);
    while(m<cash && j<n){
     ml=m;dl=d;
     N a=v[i][j],e=v[1-i][j];
     d=divi(W(250)*a*e*P,W(24)*R*(9*e+a),up);
     m=d+assets[j++];
     assert(m>ml);
    }
    N c;
    if(up){
     c=divi(cash-inc,25,true)+top[i];
     if(cash<=m)c=min(c,d-(m-cash)/25);
     c=min(c,cash);
    } else c=(j==1&&cash<=m)?cash:(cash<=m?dl+(cash-ml)/25:d+(cash-m)/25);
    assert(c>0);
    u.push_back(c);
   }
  }
  if(up)for(int i=0;i<2;i++)cap[i]=top[i];
  v.swap(q);
 }
 for(int i=0;i<2;i++){
  for(size_t j=0;j<assets.size();++j)
   v[i][j]-=divi(W(z[0].r)*assets[j],25*P,!up);
  v[i].push_back(cap[i]);
 }
 return v;
}
int main(){
 for(N a=0;a<=60*P;a+=(a<4*P?P/400:a<15*P?P/100:P/20))assets.push_back(a);
 int n;
 while(cin>>n){
  vector<Price> lo(n),hi(n);
  for(int i=0;i<n;i++)assert(cin>>lo[i].r>>lo[i].w>>hi[i].r>>hi[i].w);
  auto l=bound(lo,false),h=bound(hi,true);
  for(size_t j=0;j<=assets.size();j++)
   cout<<(j==assets.size()?-1:assets[j])<<' '<<l[0][j]<<' '<<h[0][j]<<' '<<l[1][j]<<' '<<h[1][j]<<'\n';
 }
}
