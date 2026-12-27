#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <tuple>
#include <map>
#include <vector>
using namespace std;
using L=long long;
using W=__int128_t;
const L P=1000000000, H=1000000, A=P/50;
const int N=184;
int gam;
L down(W a,L b=P){return a/b;}
L up(W a,L b=P){return (a+b-1)/b;}
L mul(W a,W b){return down(a*b);}
W pw(W a){return a;}
L rt(W a){return a;}
struct Price{
 L w,Wu,r,R,f,F,g,G,o,O,l[2],u[2];
 Price(L x,bool old=false){
  L j=pow((long double)x/P,.36L)*P;
  const W q=W(P)*100000;
  auto power=[&](L u,int n,bool uo){W a=q;for(int i=0;i<n;i++)a=(a*u+(uo?P-1:0))/P;return a;};
  while(power(j,25,true)>power(x,9,false))j--;
  L k=j+1;while(power(k,25,false)<=power(x,9,true))k++;
  w=j;Wu=k;
  o=920*H+down(W(w)*341*P,2700*x);O=920*H+up(W(Wu)*341*P,2700*x);
  r=928*H+down(W(w)*341*P,3000*x);R=928*H+up(W(Wu)*341*P,3000*x);
  if(old)r=o,R=O;
  for(int i:{0,1}){
   l[i]=(4+2*i)*w/5+(old?0:9*w/160-up(243*x,6820));
   u[i]=up((4+2*i)*Wu,5)+(old?0:up(9*Wu,160)-243*x/6820);
  }
  f=92*x/100+341*w/972; F=up(92*x,100)+up(341*Wu,972);
  g=24*r/25;G=up(24*R,25);
 }
 L slope() const {
   return max(0LL,P-up(W(G)*P,r));
 }
};
const Price& pr(L x){static map<pair<int,L>, Price> cache; return cache.try_emplace({gam,x},x).first->second;}
L cap,h,t,p;
void setcap(L z,L J){cap=z;h=J;t=gam==2?940:950;p=40*H;}
L T(L z){return P+(z>P?h*(min(z,cap)-P):(t*(z-P)-999))/1000;}
struct Tab{
 L v[2][N+1];
 void init(L y){
  for(auto &row:v)for(auto &x:row)x=y;
 }
 void threshold(L z){
  L R=pr(z).R;
  const W k=pw(P)*P;
  for(int j=0;j<=N;j++){
   L a[2];
   for(int i:{0,1})a[i]=(k-1)/pw(v[i][j])+1;
   for(int i:{0,1}){
    L m=up((W(9)*a[i]+a[1-i])*R*24,250*P);
    v[i][j]=A*j+rt(k/m);
   }
  }
 }
 L chord(int i,L M,int &k){
  auto row=v[i];
  while(k<=N && row[k]<M)k++;
  if(!k)return M;
  if(k>N)return row[N]-A*N+mul(M-row[N],p);
  return M-A*k+down(W(A)*(row[k]-M),row[k]-row[k-1]);
 }
 void at(L z){
  auto a=pr(z); Tab w;
  for(int i:{0,1}){
   int k=0;
   for(int j=0;j<=N;j++)w.v[i][j]=chord(i,a.l[i]+mul(a.r,A*j),k);
  }
  *this=w;
 }
 L test(L x,L y){
  auto a=pr(x);
  L c=0;
  for(int i:{0,1}){int k=0;c+=chord(i,a.l[i],k);}
  return a.F-y-c*682/6075-mul(mul(p,a.r),x);
 }
 void forecast(L z){
  vector<L> y={z};
  for(int j=0;j<175;j++)y.push_back(T(y.back()));
  init(z>=P?800*H:700*H);
  threshold(y.back());
  for(int j=174;j>=0;j--){at(y[j]);threshold(y[j]);}
 }
};
L hi(W a,W b){return up(a*b);}
void require(bool b){if(!b){cerr<<"corridor check failed\n";exit(1);}}
void tangent(int Z,int j){
 setcap(Z*H,j);
 L h=H*j;
 require(pr(T(cap)).g+pr(T(cap)).o>P+h);
 for(L l=P;l<cap;l+=H){
  L u=l+H,a=T(l),b=T(u);
  auto ax=pr(a),bx=pr(b);
  L cost=hi(69836800,h);
  cost=up(W(cost)*ax.Wu,a);cost=up(W(cost)*P,a);
  cost=hi(cost,pr(u).F-b);
  for(int i=1;i<gam;i++)cost=up(W(cost)*P,bx.g);
  L slope=mul(bx.g,pr(u).o-h)-hi(h,ax.O-h)-up(cost,gam);
  W gap=l==P?0:W(pr(l).f-a)*ax.g-W(ax.F-T(a))*P;
  require(gap>=0 && gap+W(slope)*H>0);
 }
}
const L B=2*H; const int J=1840;
const L D=1000000000000000LL;
L mean(L a,L b,L r){
 const W k=pw(P)*P;
 W u=k/pw(a),v=k/pw(b);
 L m=down((9*u+v)*r*24,250*P);
 return rt(k/m)+1;
}
struct Upper{
 L v[2][J+1];
 void init(){
  for(auto&row:v)for(auto&u:row)u=P*20;
 }
 void pass(L z,bool old){
  Price a(z,old);Upper w;
  for(int i:{0,1}){
   int k=0;
   for(int j=0;j<=J;j++){
    L m=a.u[i]+up(W(a.R)*(B*j));
    while(k<=J&&v[i][k]<=m)k++;
    L n=max(0,k-1)*B;
    if(k<=J)n=max(n,k*B-up(W(P-p)*(v[i][k]-m)));
    w.v[i][j]=m-n;
   }
  }
  for(int i:{0,1})for(int j=0;j<=J;j++)
   v[i][j]=max(j?v[i][j-1]:0LL,j*B+mean(w.v[i][j],w.v[1-i][j],a.r));
 }
 void anchor(L z,bool old=false){
  init();
  for(int k=0;k<300;k++)pass(z,old);
 }
};
int prevk[2][J+1];
struct Law{
 L v[2][J+1];
 void init(){
  for(auto&row:v)fill(row,row+J+1,0),row[0]=D/2;
 }
 void step(Upper& a,L z,Law& w){
  auto l=pr(z);
  for(auto&row:w.v)fill(row,row+J+1,0);
  for(int i:{0,1}){
   int k=0;
   for(int j=0;j<=J;j++)if(v[i][j]){
    L m=l.l[i]+mul(l.r,B*j);
    while(k<J&&a.v[i][k+1]<=m)k++;
    int n=min(k,prevk[i][j]);w.v[i][n]+=9*v[i][j];
    w.v[1-i][n]+=v[i][j];
   }
  }
  for(auto&row:w.v){row[0]=D/2;for(int j=1;j<=J;j++)row[0]-=(row[j]/=10);}
 }
 L test(Tab &d,L x,L y){
  auto a=pr(x);
  W c=0,e=0;
  for(int i:{0,1}){
   int k=0;
   for(int j=0;j<=J;j++)if(v[i][j]){
    L m=a.l[i]+mul(a.r,B*j);
    c+=W(v[i][j])*d.chord(i,m,k);
    e+=W(v[i][j])*(B*j);
   }
  }
  return a.F-y-down(c*1364,D*6075)-mul(mul(p,a.r),x-up(e*1364,D*6075));
 }
};
const int I=100;
static Law laws[I+1];
bool force(int Z,int Y,bool output){
 L z=Z*H,y=Y*H,s0=1079*H;
 L Jj=870;
 setcap(z,Jj);
 Tab d; d.forecast(y);
 Upper a;
 vector<L> b={y};
 vector<vector<L>> mat;
 for(int i=1;i<=I;i++)laws[i].init();
 for(int k=0;k<40;k++){
  if(k){
   if(k==1){
   L lo=1075*H; a.anchor(1079*H,true);Price l(lo,true);
   for(int ii:{0,1})for(int j=0,k=0;j<=J;j++){
    L m=l.w*(4+2*ii)/5+mul(l.r,B*j);
    while(k<J&&a.v[ii][k+1]<=m)k++; prevk[ii][j]=k;
   }
   a.anchor(z);
  }
   for(int i=b.size()-1;i>1;i--)laws[i].step(a,b[i],laws[i-1]);
  }
  auto w=d; int len=b.size();
  for(int i=1;i<=I;i++){
   L l=P,u=z,yy=b[i-1];
   auto gap=[&](L x){return laws[i].test(w,x,yy)+1000;};
   L fl=gap(l),fu=gap(u);
   if(fu<0){
    if(*min_element(b.begin(),b.begin()+i)<=s0)break;
    if(output){
     cerr<<"Pass "<<gam<<" "<<Z<<" "<<Y<<" round "<<k<<" date "<<i<<" final "<<fu<<endl;
     b.resize(i); b.push_back(z);mat.push_back(b);
     cout<<gam<<" "<<z<<" "<<y<<" "<<Jj<<" "<<mat.size()<<endl;
     for(auto&row:mat){cout<<row.size()-1;for(size_t j=1;j<row.size();j++)cout<<" "<<row[j];cout<<endl;}
    }
    return true;
   }
   if(fl>=0)break;
   for(int f=0;f<8;f++){
    L m=l+down(W(-fl)*(u-l),fu-fl);
    if(m<=l||m>=u)break;
    L fm=gap(m);
    if(fm<0)l=m,fl=fm;else u=m,fu=fm;
   }
   if(u-l>1000&&gap(u-1000)<0)l=u-1000;
   if(l==P)break;
   if(i==(int)b.size())b.push_back(l);else b[i]=max(b[i],l);
   w.at(b[i]);w.threshold(b[i]);
  }
  mat.push_back(b);
  if(b.size()<=2||k>35&&len==int(b.size()))break;
 }
 if(output)cerr<<"FAIL "<<gam<<" "<<Z<<" "<<Y<<" len "<<b.size()<<" last "<<b.back()*1./P<<endl;
 return false;
}
int main(){
 gam=1;
 require(pr(1075*H).o>1040490000 && pr(1079*H).O<1040440000);
 require(pr(11*P).F<11*P);
 tangent(1420,870);
 Tab d; d.forecast(1420*H); require(d.test(1420*H,1420*H)<0);
 vector<int> caps={1420,1300,1240,1220,1210,1200,1190,1180,1170,1160,1150};
 for(int i=1;i<int(caps.size());i++)require(force(caps[i-1],caps[i],true));
}
