#include "trial_proposal.hpp"
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Assertions and strict arithmetic required"
#endif
using namespace std;
using D=long double;
using V=vector<double>;
using Rows=vector<array<long long,3>>;
constexpr D Rl=1.0390110223L,Rh=1.0390110235L;
constexpr int T=900;
struct bounds{D l,h;};
bounds rr[T+1],ww[T+1];D v[T+1],s;
D pwr(D x,int k){D u=1;while(k){if(k%2)u*=x;x*=x;k/=2;}return u;}
void prices(int experiment){
 ifstream f(experiment?"minus.txt":"plus.txt");
 for(int j=0;j<T;j++){
  long long a;assert(f>>a&&abs(a)<16000000000LL);
  v[j]=a/1e12L;
 }
 v[T]=0;s=1+v[0];D A=experiment?.99L:1.01L;
 assert(pwr(s-1e-12L,16)*pwr(A,25)<1-1e-13L&&pwr(s+1e-12L,16)*pwr(A,25)>1+1e-13L);
 for(int j=0;j<=T;j++){
  D x=1+v[j],d=j?1e-16L:1.01e-12L;
  D w=powl(x,.36L),e=j?1e-14L:1e-12L;
  assert(pwr(w-e,25)<pwr(x-d,9)-1e-14L&&pwr(w+e,25)>pwr(x+d,9)+1e-14L);
  ww[j]={w-e,w+e};
  rr[j]={.92L+(Rl-.92L)*(w-e)/(x+d)-1e-16L,.92L+(Rh-.92L)*(w+e)/(x-d)+1e-16L};
  assert(experiment?(rr[j].l>1.03775L&&rr[j].h<1.039012L):(rr[j].l>1.039011L&&rr[j].h<1.04025L));
 }
}
struct tab {V x,c[2];};
tab stat[4],last;
array<vector<tab>,2> seq;
tab read(const Rows& data){
 tab p;
 for(auto row:data){
  D x=row[0]/1e13L;
  assert(x>=0&&x<=151&&(p.x.empty()?x==0:x>p.x.back()+1e-7L));
  p.x.push_back(x);
  for(int i=0;i<2;i++){
   D y=row[i+1]/1e13L;
   assert(y>.75&&y<8&&(p.c[i].empty()||y>p.c[i].back()+1e-13L));
   if(!p.c[i].empty())assert(y-p.c[i].back()<1.99L*(x-p.x[p.x.size()-2]));
   p.c[i].push_back(y);
  }
 }
 assert(p.x.back()>120);
 return p;
}
void verify(const tab&p,const tab&q,bool up,D r,D w,D R,int id,int date){
 for(int i=0;i<2;i++){
  int n=q.x.size();vector<D> d(n),x(n);
  D inc=w*(.8L+.4L*i),sign=up?1:-1;
  for(int j=0;j<n;j++){
   D a=q.c[i][j],b=q.c[1-i][j];
   d[j]=1/sqrtl(.96L*R*(.9L/(a*a)+.1L/(b*b)));
  }
  D prev=0;
  for(int j=0;j<n;j++){
   D m=0;
   if(up&&j+1<n){
    D a=q.c[i][j],b=q.c[1-i][j],A=q.c[i][j+1],B=q.c[1-i][j+1],g=fabsl(A/a-B/b);
    m=.09376L*d[j+1]*g*g;
   }
   d[j]+=sign*1e-13L+max(prev,m);prev=m;
   x[j]=(D(q.x[j])+d[j]-inc)/r;
   assert(!j||x[j]-x[j-1]>1e-8L);
   assert(!j||d[j]>d[j-1]);
  }
  assert(x.back()>p.x.back()+1e-12L);
  D margin=1,where=0;
  int k=0;
  for(int j=0;j<int(p.x.size());j++){
   D b=p.x[j],u=p.c[i][j];while(x[k]<b)k++;
   auto y=k?d[k]+(b-x[k])*(d[k]-d[k-1])/(x[k]-x[k-1]):r*b+inc;
   D m=sign*(u-y);
   if(m<margin)margin=m,where=b;
  }
  k=1;
  for(int j=0;j<n;j++){
   D b=x[j];if(b<0||b>p.x.back())continue;
   while(p.x[k]<b)k++;
   D c=p.c[i][k]+(b-p.x[k])*(p.c[i][k]-p.c[i][k-1])/(p.x[k]-p.x[k-1]);
   D m=sign*(c-d[j]);if(m<margin)margin=m,where=b;
  }
  if(margin<1e-13L){cerr<<"FAIL id "<<id<<" date "<<date<<" i "<<i<<" margin "<<margin<<" where "<<where<<"\n";exit(1);}
 }
}
void accept(int id,int date,const Rows& data){
 tab p=read(data);
 bool up=id%2;
 if(date<0){
  D r=id<2?Rl:Rh;
  verify(p,p,up,r,1,r,id,date);
  stat[id]=move(p);
  cerr<<"verified station "<<id<<"\n";
 }else{
  if(date==T-1){
   last=stat[up?1:2];
   for(int i=0;i<2;i++)for(int j=0;j<int(last.x.size());j++)last.c[i][j]+=(up?1:-1)*last.x[j]*(Rh-Rl);
  }
  verify(p,last,up,up?rr[date].h:rr[date].l,up?ww[date].h:ww[date].l,up?rr[date+1].l:rr[date+1].h,id,date);
  last=move(p);
  if(date%100==0)cerr<<"verified date "<<id<<" "<<date<<"\n";
 }
}
#include "law.hpp"
bool cached=false;
Rows previous[4];
void verify_all(int id,int date,const Rows& data){
 if(date<0&&cached){assert(data==previous[id]);return;}
 accept(id,date,data);
 if(date<0){previous[id]=data;station(id);}else{
  path.push_back(last);
  if(!date)forward(id==4);
 }
}
