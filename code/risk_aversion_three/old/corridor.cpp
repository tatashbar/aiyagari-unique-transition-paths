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
W pw(W a){return gam==2?a*a:a*a*a;}
L rt(W a){
 L b=gam==2?sqrt((long double)a):cbrt((long double)a);
 while(pw(b)>a)--b;
 while(pw(b+1)<=a)++b;
 return b;
}
struct Price{
 L w,Wu,r,R,f,F,g,G;
 Price(L x){
  L j=pow((long double)x/P,.36L)*P;
  const W q=W(P)*100000;
  auto power=[&](L u,int n,bool uo){W a=q;for(int i=0;i<n;i++)a=(a*u+(uo?P-1:0))/P;return a;};
  while(power(j,25,true)>power(x,9,false))j--;
  L k=j+1;while(power(k,25,false)<=power(x,9,true))k++;
  w=j;Wu=k;
  r=920*H+down(W(w)*73*P,600*x);R=920*H+up(W(Wu)*73*P,600*x);
  f=92*x/100+73*w/216; F=up(92*x,100)+up(73*Wu,216);
  g=rt((pw(P)/P)*24*r/25);G=rt((pw(P)/P)*24*R/25)+1;
 }
 L slope() const {
   return max(0LL,P-up(W(G)*P,r));
 }
};
const Price& pr(L x){static map<pair<int,L>, Price> cache; return cache.try_emplace({gam,x},x).first->second;}
L cap,h,t,p;
void setcap(L z,L J){cap=z;h=J;t=gam==2?940:950;p=pr(z).slope();}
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
   for(int j=0;j<=N;j++)w.v[i][j]=chord(i,a.w*(4+2*i)/5+mul(a.r,A*j),k);
  }
  *this=w;
 }
 L test(L x,L y){
  auto a=pr(x);
  L c=0;
  for(int i:{0,1}){int k=0;c+=chord(i,a.w*(4+2*i)/5,k);}
  return a.F-y-c*73/675-mul(mul(p,a.r),x);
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
 require(pr(T(cap)).g+pr(T(cap)).r>P+h);
 for(L l=P;l<cap;l+=H){
  L u=l+H,a=T(l),b=T(u);
  auto ax=pr(a),bx=pr(b);
  L cost=hi(74752000,h);
  cost=up(W(cost)*ax.Wu,a);cost=up(W(cost)*P,a);
  cost=hi(cost,pr(u).F-b);
  for(int i=1;i<gam;i++)cost=up(W(cost)*P,bx.g);
  L slope=mul(bx.g,pr(u).r-h)-hi(h,ax.R-h)-up(cost,gam);
  W gap=l==P?0:W(pr(l).f-a)*ax.g-W(ax.F-T(a))*P;
  require(gap>=0 && gap+W(slope)*H>0);
 }
}
void preliminary(){
 L lo=890*H;
 L Ls=(gam==2?1034:1057)*H;
 require(pr(Ls).r>(gam==2?1039020:1037360)*1000LL);
 require(pr(Ls+2*H).R<(gam==2?1039000:1037330)*1000LL);
 require(Ls*861>lo*1000 && (Ls+2*H)*1180<P*1250);
 auto a0=pr(lo),a1=pr(1270*H);
 require((a1.w-a0.Wu)*80>(a0.R-a1.r)*368);
 L h=t*H;
 for(L l=lo;l<P;l+=H){
  L u=l+H,a=T(l),b=T(u);
  auto ax=pr(a),bx=pr(b);
  L cost=mul(74752000,h);
  cost=down(W(cost)*bx.w,b);cost=down(W(cost)*P,b);
  cost=mul(cost,pr(l).f-a);
  for(int i=1;i<gam;i++)cost=down(W(cost)*P,ax.G);
  L slope=hi(ax.G,pr(l).R-h)-mul(h,bx.r-h)-cost/gam;
  require(slope<0);
 }
 require(675*(pr(5*P).F-5*P)<146*P);
 require(675*(pr(4700*H).F-5*P)<146*800*H);
 L z[26];z[0]=4700*H;
 for(int i=1;i<=25;i++)z[i]=T(z[i-1]);
 L v=800*H;
 for(int i=24;i>=0;i--)v=min(pr(z[i]).w*4/5,down(W(v)*P,pr(z[i+1]).G));
 require(v>P);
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
 void pass(L z){
  auto a=pr(z);Upper w;
  for(int i:{0,1}){
   int k=0;
   for(int j=0;j<=J;j++){
    L m=up(a.Wu*(4+2*i),5)+up(W(a.R)*(B*j));
    while(k<=J&&v[i][k]<=m)k++;
    L n=max(0,k-1)*B;
    if(k<=J)n=max(n,k*B-up(W(P-p)*(v[i][k]-m)));
    w.v[i][j]=m-n;
   }
  }
  for(int i:{0,1})for(int j=0;j<=J;j++)
   v[i][j]=max(j?v[i][j-1]:0LL,j*B+mean(w.v[i][j],w.v[1-i][j],a.r));
 }
 void anchor(L z){
  init();
  for(int k=0;k<300;k++)pass(z);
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
    L m=(4+2*i)*l.w/5+mul(l.r,B*j);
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
    L m=a.w*(4+2*i)/5+mul(a.r,B*j);
    c+=W(v[i][j])*d.chord(i,m,k);
    e+=W(v[i][j])*(B*j);
   }
  }
  return a.F-y-down(c*146,D*675)-mul(mul(p,a.r),x-up(e*146,D*675));
 }
};
const int I=100;
static Law laws[I+1];
bool force(int Z,int Y,bool output){
 L z=Z*H,y=Y*H,s0=1250*H;
 L Jj=gam==2?(Z>2000?900:Z>1400?913:Z>1280?917:920):(Z>3000?921:Z>2000?925:Z>1600?930:Z>1460?933:935);
 setcap(z,Jj);
 Tab d; d.forecast(y);
 Upper a;
 vector<L> b={y};
 vector<vector<L>> mat;
 for(int i=1;i<=I;i++)laws[i].init();
 for(int k=0;k<40;k++){
  if(k){
   if(k==1){
   L lo=(gam==2?1034:1057)*H; a.anchor(lo+2*H);auto l=pr(lo);
   for(int ii:{0,1})for(int j=0,k=0;j<=J;j++){
    L m=l.w*(4+2*ii)/5+mul(l.r,min(B*J,B*j*100/86));
    while(k<J&&a.v[ii][k+1]<=m)k++; prevk[ii][j]=86*k/100;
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
 for(gam=2;gam<=3;gam++){
  tangent(5000,gam==2?900:921); preliminary();
  if(gam==2){tangent(2000,913);tangent(1400,917);tangent(1280,920);}
  else{tangent(3000,925);tangent(2000,930);tangent(1600,933);tangent(1460,935);}
  vector<int> caps=gam==2?vector<int>{5000,3000,2500,2000,1800,1650,1550,1470,1400,1350,1320,1300,1290,1280,1270}:vector<int>{5000,3000,2500,2200,2000,1800,1700,1650,1600,1550,1525,1500,1480,1460,1450,1440,1430,1425,1420};
  for(int i=1;i<int(caps.size());i++)require(force(caps[i-1],caps[i],true));
 }
}
