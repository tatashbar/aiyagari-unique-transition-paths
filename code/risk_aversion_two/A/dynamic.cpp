// Dated threshold and joint tail enclosures. Run in the output directory.
#ifdef NDEBUG
#error assertions must remain active
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I P=1000000000,STEP=P/200, seed=0; I p=P*38/1000;
constexpr int N=32000;
inline I dn(W a,I b=P){return a/b;}
inline I up(W a,I b=P){return (a+b-1)/b;}
inline I root(W s){
 I b=sqrt((double)s);
 while(W(b)*b>s)--b;
 while(W(b+1)*(b+1)<=s)++b;
 return b;
}
inline I hm(I a,I b,bool hi){
 if(a<=0||b<=0)return 0;
 const W v=W(P)*P*P*100000;
 W av=v/(W(a)*a),bv=v/(W(b)*b);
 return root(v*10/(9*av+bv+(hi?0:10)))+hi;
}
struct Price{
 I w,Wg,r,R,g,G;
 Price(I x){
  auto powlim=[](I x,int n,bool hi){W a=W(P)*100000; for(int j=0;j<n;j++)a=(a*x+(hi?P-1:0))/P;return a;};
  w=pow((double)x/P,.36)*P;
  while(powlim(w,25,true)>powlim(x,9,false))w--;
  Wg=w+1;while(powlim(Wg,25,false)<=powlim(x,9,true))Wg++;
  r=P*92/100+dn(W(119011022)*w,x); R=P*92/100+up(W(119011024)*Wg,x);
  g=root(W(24)*P*r/25); G=root(W(24)*P*R/25)+1;
  assert(W(P-p)*(P-p)*r>=W(96)*P*P*P/100);
 }
 I low(int i,I a) const{return w*(4+2*i)/5+dn(W(r)*a);}
 I high(int i,I a) const{return up(Wg*(4+2*i),5)+up(W(R)*a);}
};
struct Box{
 I e,m,h;
 Price k[2];
 Box(I a,I b):e(a),m(up(60*W(b-a)*(b-a),100*P)),h(up(W(b-a)*(b-a),500*P)),k{Price(P+a),Price(P+b)}{}
};
struct Row{
 I d[N+1];
 I lo(I m,int& j)const{
  while(j<=N&&d[j]+STEP*j<m)++j;
  if(!j)return m;
  if(j>N)return d[N]+dn(W(p)*(m-d[N]-N*STEP));
  return m-j*STEP+dn(W(STEP)*(d[j]+STEP*j-m),d[j]-d[j-1]+STEP);
 }
 I hi(I m,int& j)const{
  while(j<=N&&d[j]+STEP*j<=m)++j;
  if(!j)return m;
  if(j>N)return m-N*STEP;
  return m-max((j-1)*STEP,j*STEP-up(W(P-p)*(d[j]+STEP*j-m)));
 }
};
struct Tab{
 Row l[2],u[2];
 void init(){
  for(int i:{0,1})for(int j=0;j<=N;j++){l[i].d[j]=0;u[i].d[j]=200*P;}
 }
 void back(Tab& from,const Box& z){
  int kl[2][2]={},ku[2]={};
  for(int j=0;j<=N;j++){
   I a=STEP*j,c[2][2],d[2];
   for(int i:{0,1}){
    I m[2]={z.k[0].high(i,a),z.k[1].high(i,a)},y=max(m[0],m[1]);
    I cup=from.u[i].hi(y,ku[i]);d[i]=0;
    for(int k:{0,1}){
     I b=from.l[i].lo(z.k[k].low(i,a)-z.m,kl[i][k]);
     c[k][i]=dn(W(P)*b,z.k[k].G+z.h);
     d[i]=max(d[i],up(W(P)*(cup-dn(W(p)*(y-m[k]))),z.k[k].g));
    }
   }
   for(int i:{0,1}){
    I v=min(hm(c[0][i],c[0][1-i],false),hm(c[1][i],c[1][1-i],false));
    l[i].d[j]=max(j?l[i].d[j-1]:0LL,v-5);
    u[i].d[j]=max(j?u[i].d[j-1]:0LL,hm(d[i],d[1-i],true)+5);
    assert(l[i].d[j]<=u[i].d[j]);
   }
  }
 }
 void anchor(const Box& z){
  static Tab tmp;init();
  for(int t=0;t<500;t+=2){tmp.back(*this,z);back(tmp,z);}
 }
 void print(int t){
  char path[128];snprintf(path,sizeof(path),"d%d.txt",t);
  FILE *f=fopen(path,"w");assert(f);
  for(int j=0;j<=N;j++)fprintf(f,"%lld %lld %lld %lld %lld\n",STEP*j,l[0].d[j],l[1].d[j],u[0].d[j],u[1].d[j]);
  fclose(f);
  for(int i:{0,1}){cerr<<t<<" "<<i;for(int j:{0,200,1000,2000,4000,12000,32000})cerr<<" "<<l[i].d[j]*1./P<<":"<<(u[i].d[j]-l[i].d[j])*1./P;cerr<<endl;}
 }
};
Tab stat,T[97];
I L[97],U[97];int s0,s1;
Box price(int t){return Box(L[t],U[t]);}
void setup(){
 cin>>s0>>s1>>p;
 for(int t=0;t<=96;t++)cin>>L[t]>>U[t];assert(cin);
 I save=p;p=38000000;
 stat.anchor(Box(0,0));stat.print(-1);p=save;
 p=38000000;T[96].anchor(price(96));T[96].print(96);
 for(int t=95;t>=0;t--){if(t==62)p=save;T[t].back(T[t+1],price(t+1));}
 for(int i:{0,4,8,16,32,64}){
   static Tab q;q=T[i];
   for(int t=i+1;t<=(i==0?4:min(96,i*2));t++)for(int j=0;j<=N;j++)for(int k=0;k<2;k++){
    q.l[k].d[j]=min(q.l[k].d[j],T[t].l[k].d[j]);q.u[k].d[j]=max(q.u[k].d[j],T[t].u[k].d[j]);
   }
   q.print(i);
 }
}
constexpr int M=160000;
constexpr I WSTEP=P/1000,D=100000000000000000;
struct Map{
 int J[2][M+1],excess=M+1;
 void build(Tab& d,Box z,bool hi,bool stat){
  excess=M+1;
  for(int i:{0,1}){
   int k=0,n=0;
   for(int j=0;j<=M;j++){
    I a=WSTEP*j,v;
    if(hi){
     I m=max(z.k[0].high(i,a),z.k[1].high(i,a));
     v=up(m-d.l[i].lo(m,k)+10,WSTEP);
    }else{
     I m=min(z.k[0].low(i,a),z.k[1].low(i,a))-z.m;
     v=dn(max(0LL,m-d.u[i].hi(m,k)-10),WSTEP);
    }
    if(stat)v=min(v,110000LL);
    while(n<=M&&n<=v)J[i][n++]=j;
    if(hi&&v>M)excess=min(excess,j);
   }
   while(n<=M)J[i][n++]=M+1;
  }
 }
};
struct Law{
 I q[2][M+2];
 void start(int a){
  for(auto& v:q)for(int j=0;j<=M+1;j++)v[j]=j<=a?D/2:0;
 }
 void reset(Law& f,int s){
  for(int i:{0,1})for(int j=0;j<=M;j++)q[i][j]=f.q[i][min(M+1,s==s1&&j?1+(j-1)*1000/s:(1000*j+s-1)/s)];
 }
 template<bool hi,bool tail> void pass(Law& f,Map& a,Law& hold){
  if(hi)assert(!f.q[0][a.excess]&&!f.q[1][a.excess]);
  for(int j=0;j<=M;j++){
   I x=f.q[0][a.J[0][j]],y=f.q[1][a.J[1][j]];
   I l=(9*x+y+9*hi)/10,h=(x+9*y+9*hi)/10;
   if(tail){
    l=hi?max(l,hold.q[0][j]):min(l,hold.q[0][j]);
    h=hi?max(h,hold.q[1][j]):min(h,hold.q[1][j]);
   }
   q[0][j]=l;q[1][j]=h;
  }
 }
 int reach(){
  int j=M;
  while(j>0&&q[0][j]+q[1][j]==0)j--;
  return j;
 }
 void merge(Law& a,bool hi){
  for(int i:{0,1})for(int j=0;j<=M;j++)
   q[i][j]=hi?max(q[i][j],a.q[i][j]):min(q[i][j],a.q[i][j]);
 }
 void report(int t){
  W mean=0,mom=0;
  for(int i:{0,1})for(int j=0;j<=M;j++){
   I mass=q[i][j]-q[i][j+1];assert(mass>=0);
   mean+=W(mass)*j;mom+=W(mass)*max(0,j-16000)*max(0,j-16000);
  }
  cerr<<"law "<<t<<" support "<<reach()/1000.<<" mean "<<mean*1.e-20<<" tail "<<mom*1.e-23<<endl;
  if(t>=0)assert(reach()<=160000);
 }
};
const int date[]={0,4,8,16,32,64};
Law pack[2][7];
template<bool hi>void run(){
 static Law a,b,hold;
 static Map v;
 I save=p;p=38000000;v.build(stat,Box(0,0),hi,true);
 p=save;a.start(hi?110000:0);
 for(int t=0;t<2300;t+=2){b.pass<hi,false>(a,v,hold);a.pass<hi,false>(b,v,hold);}
 a.report(-1);
 pack[hi][6]=a;
 b.reset(a,hi?s1:s0);
 int j=-1;
 for(int t=0;t<96;t++){
  Law& now=t%2?a:b;
  Law& next=t%2?b:a;
  if(t==64)p=38000000;if(j<5&&t==date[j+1])pack[hi][++j]=now;else pack[hi][j].merge(now,hi);
  v.build(T[t],price(t),hi,false);
  next.pass<hi,false>(now,v,hold);
 }
 hold=b;hold.report(96);
 v.build(T[96],price(96),hi,false);
 a.start(hi?160000:0);
 for(int t=0;t<2300;t+=2){b.pass<hi,true>(a,v,hold);a.pass<hi,true>(b,v,hold);}
 pack[hi][5].merge(a,hi);p=save;
 for(int k=0;k<6;k++)pack[hi][k].report(date[k]);
}
void save(){
 for(int t=0;t<=6;t++){
  char path[64];snprintf(path,sizeof(path),"q%d.txt",t==6?-1:date[t]);
  FILE *f=fopen(path,"w");assert(f);
  for(int j=0;j<=M;j+=10)fprintf(f,"%lld %lld %lld %lld %lld\n",j*WSTEP,pack[0][t].q[0][j],pack[0][t].q[1][j],pack[1][t].q[0][j],pack[1][t].q[1][j]);
  fclose(f);
 }
}
int main(){setup(); run<false>(); run<true>(); save();}
