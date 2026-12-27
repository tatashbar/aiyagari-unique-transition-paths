// Guarded binary64 arithmetic. Compile -fno-fast-math -ffp-contract=off.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error enable assertions
#endif
#ifdef __FAST_MATH__
#error disable fast math
#endif
static_assert(numeric_limits<double>::is_iec559 && FLT_EVAL_METHOD==0);
using Z=long long;using W=__int128;
const Z MASS=100000000000000000LL;
double dn(double x){return x-(abs(x)*5.e-15+1.e-23);}
double up(double x){return x+(abs(x)*5.e-15+1.e-23);}
struct I{
 double l,h;
 I(double x=0):l(dn(x)),h(up(x)){}
 I(double a,double b):l(a),h(b){}
};
I pt(double x){return {x,x};}
I operator+(I x,I y){return {dn(x.l+y.l),up(x.h+y.h)};}
I operator-(I x){return {-x.h,-x.l};}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
 if(x.l>=0 && y.l>=0)return {dn(x.l*y.l),up(x.h*y.h)};
 auto v=minmax({x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h});
 return {dn(v.first),up(v.second)};
}
I operator/(I x,I y){assert(y.l>0);return x*I(dn(1/y.h),up(1/y.l));}
I sq(I x){I u=x*x;u.l=max(0.,u.l);return u;}
I cb(I x){return x*x*x;}
I pw(I x,int k){I a=1;while(k-->0)a=a*x;return a;}
I root(I x){
 assert(x.l>0);
 double a=cbrt(x.l)*(1-1e-12),b=cbrt(x.h)*(1+1e-12);
 assert(a>0&&cb(pt(a)).h<=x.l&&cb(pt(b)).l>=x.h);
 return {a,b};
}
I wage(I x){
 I v=x-1;assert(v.l>-.41&&v.h<.41);
 I w=1,z=1;for(int j=1;j<=60;j++){z=z*v*(I(1.36)-j)/j;w=w+z;}
 return w+I(-1e-21,1e-21);
}
const I prem(.117329999999,.117360000001),S=I(.5625)/prem;
I ret(I x){return .92+prem*wage(x)/x;}
I gross(I x){return {ret(pt(x.h)).l,ret(pt(x.l)).h};}
pair<I,I> sec(I x,I y){
 I v=(y-x)/x;assert(v.l>-.60&&v.h<.60);
 I a=.36,f=a;
 for(int j=2;j<=105;j++){a=a*v*(I(1.36)-j)/j;f=f+a;}
 I z=wage(x)/x;f=z*(f+I(-1.e-21,1.e-21));
 return {f,prem*(z-f)/y};
}
struct Market{
 I r,w;
 Market(I x):r(gross(x)),w(wage(pt(x.l)).l,wage(pt(x.h)).h){}
 I cash(I b,int i)const{return r*b+(i?1.2:.8)*w;}
};
struct Triple{I a,b,c;};
struct Price{
 I v,f,e,r,T0,T1,T2,w;
 Price(I x,I diff):v(diff){
  I y=x+diff;
  auto u=sec(pt(x.l),pt(y.l)),l=sec(pt(x.h),pt(y.h));
  f={l.first.l,u.first.h};e={l.second.l,u.second.h};
  I R=gross(x);r=gross(y);
  w=I(wage(pt(y.l)).l,wage(pt(y.h)).h);
  I g=root(.96*R),p=root(R/r);
  T0=g; T1=g*p; T2=g*sq(p); // T_j/r
 }
};
struct Knot{I a,m[4],d[4];};
Knot knots[32001];
struct Law{Z l[2],u[2];} law[16001];
I slope,band[97];
int s0,s1;
void readBand(string path){
 ifstream f(path+"/band");Z p;assert(f>>s0>>s1>>p);
 slope=I(p)/1e9;assert(slope.l>0&&slope.h<1);
 for(int i=0;i<=96;i++){
  Z a,b;assert(f>>a>>b);
  band[i]=I((1+I(a)/1e9).l,(1+I(b)/1e9).h);
  assert(band[i].l>.8&&band[i].l<=band[i].h&&band[i].h<1.22);
 }
}
void readTables(string path,int E){
 ifstream f(path+"/d"+to_string(E)+".txt"),g(path+"/q"+to_string(E)+".txt");
 for(int n=0;n<=32000;n++){
  Z b;assert(f>>b&&b==n*5000000LL);
  auto &q=knots[n];q.a=I(b)/1.e9;
  for(int j=0;j<4;j++){
   Z t;assert(f>>t&&t>0&&t<200000000000LL);
   q.d[j]=I(t)/1.e9;q.m[j]=q.a+q.d[j];
   if(n)assert(q.m[j].l>knots[n-1].m[j].h);
  }
 }
 for(int n=0;n<=16000;n++){
  Z b;assert(g>>b&&b==n*10000000LL);
  auto &q=law[n];assert(g>>q.l[0]>>q.l[1]>>q.u[0]>>q.u[1]);
  for(int i:{0,1}){
   assert(q.l[i]>=0&&q.u[i]>=q.l[i]&&q.u[i]<=MASS/2);
   if(!n)assert(q.l[i]==MASS/2);
   else assert(q.l[i]<=law[n-1].l[i]&&q.u[i]<=law[n-1].u[i]);
   if(n==16000)assert(q.u[i]==0);
  }
 }
}
double consumption(int i,double m,bool upper){
 int l=0,h=32001,j=i+2*upper;
 while(l<h){int k=(l+h)/2;if(knots[k].m[j].h<=m)l=k+1;else h=k;}
 if(upper){
  double a=l?knots[l-1].a.l:0;
  if(l<=32000)a=max(a,(knots[l].a-(1-slope)*pt(max(0.,up(knots[l].m[j].h-m)))).l);
  return up(m-a);
 }
 if(l==0)return min(m,knots[0].d[j].l);
 auto &u=knots[l-1];
 if(l>32000)return (u.d[j]+slope*(pt(m)-u.m[j])).l;
 auto &v=knots[l];
 return (u.d[j]+(pt(min(m,v.m[j].l))-u.m[j])*(v.d[j]-u.d[j])/(v.m[j]-u.m[j])).l;
}
I cons(int i,I m){return {consumption(i,m.l,0),consumption(i,m.h,1)};}
struct Asset{
 I b,c,H,U,V,ell;
 int i; Triple p[2];
 I Dc;
 Asset(int i,int left,int right,const Market& now,const Market& next,I m,I tau):i(i){
  I a=I(left)/100,b1=I(right)/100; b={max(0.,a.l),b1.h};ell=i?1.2:.8;
  I l=now.cash(a,i),h=now.cash(b1,i);
  c={consumption(i,l.l,0),consumption(i,h.h,1)};
  assert(c.l>0&&c.l<=c.h);
  I ss(max(0.,dn(l.l-consumption(i,l.l,1))),max(0.,up(h.h-consumption(i,h.h,0))));
  I gap=pt(max(0.,((1-slope)*now.r-1).h))*(b1-a);
  I dm(max(-b1.h,(pt(h.l)-pt(consumption(i,h.l,1))-b1-gap).l),
       max(-a.l,(pt(l.h)-pt(consumption(i,l.h,0))-a+gap).h));
  assert(dm.l<=dm.h);
  if(h.h<knots[0].d[i].l){
   ss=pt(0);dm=-b;Dc=1/cb(c)-1/cb(knots[0].d[i]);
  }else Dc=pt(0);
  H=cb(1+m*b);U=cb(1+m*dm/(1+m*b));V=1-tau*cb(c)/H;
  double lo=1.38,hi=1;
  for(int q=0;q<5;q++){
   I y=pt(ss.l)+(pt(ss.h)-pt(ss.l))*I(q,q+1)/5;
   I ratio=cons(1,next.cash(y,1))/cons(0,next.cash(y,0));
   lo=min(lo,ratio.l);hi=max(hi,ratio.h);
  }
  lo=max(lo,1.);hi=min(hi,1.38);
  assert(lo<=hi);
  I prob=i?.1:.9;
  for(int j=0;j<2;j++){
   I J=j?1.38:1.;
   auto factor=[&](int k){
    auto value=[&](I t){
     I ct=root(1-prob+prob*cb(t)),cj=root(1-prob+prob*cb(J));
     return ((1-prob+prob*pw(t,k)*pw(J,4-k))/(pw(ct,k)*pw(cj,4-k))).l;
    };
    return pt(min(value(lo),value(hi)));
   };
   p[j]={factor(1),factor(2),factor(3)};
  }
 }
};
struct Slice{int l,h;Z mass;};
vector<Slice> slices(vector<int>& grid,int i){
 vector<Slice> ans;int l=0,h=0;Z x=MASS/2;
 while(x>0){
  while(x<=law[grid[l+1]].l[i])++l;
  while(x<=law[grid[h+1]].u[i])++h;
  Z y=max(law[grid[h+1]].u[i],law[grid[l+1]].l[i]);
  assert(l<=h&&l>=0&&x>y);
  ans.push_back({l,h,x-y});x=y;
 }
 return ans;
}
