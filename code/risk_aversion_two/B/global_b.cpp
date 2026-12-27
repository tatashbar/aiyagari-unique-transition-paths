// Independent dated global comparison, gamma=2. Compile with:
// g++ -std=c++17 -O3 -static -ffp-contract=off -ftrapv global_b.cpp -o global_b
// Run ./global_b ../aim2    (directory with threshold and law bounds).
#include <bits/stdc++.h>
#include <cassert>
using namespace std;
#ifdef NDEBUG
#error requires assertions
#endif
#ifdef __FAST_MATH__
#error unsafe floating point mode
#endif
static_assert(numeric_limits<double>::is_iec559 && FLT_EVAL_METHOD==0);
using Z=long long; using Wide=__int128;
constexpr Z mass=100000000000000000LL, unit=1000000000;
constexpr double floorAbs=1e-23;
// In round-to-nearest every elementary result is widened by >10 ulps
// or by an absolute floor. Stored decimal constants are widened too.
double down(double x){assert(isfinite(x));return x-(3e-15*abs(x)+floorAbs);}
double up(double x){assert(isfinite(x));return x+(3e-15*abs(x)+floorAbs);}
struct I{
 double l,h;
 I(double x=0):l(down(x)),h(up(x)){}
 I(double a,double b):l(a),h(b){assert(a<=b);}
};
I pt(double t){return {t,t};}
I operator+(I x,I y){return {down(x.l+y.l),up(x.h+y.h)};}
I operator-(I x){return {-x.h,-x.l};}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I operator/(I x,I y){assert(y.l>0);return x*I(down(1/y.h),up(1/y.l));}
I sq(I a){I t=a*a;return {max(0.,t.l),t.h};}
I rt(I t){assert(t.l>0);return {down(sqrt(t.l)),up(sqrt(t.h))};}

const I prem(.118999999999,.119020000001);
const I S=I(.5625)/prem;
I tau=.94;
const I hs=1,ms=.041;
I mp;
I wage(I x){
 // generalized binomial series; terms beyond 36 bounded by .25^37/.75
 I v=x-1;assert(abs(v.l)<.25&&abs(v.h)<.25);
 I a=1,w=1;
 for(int i=1;i<=36;i++){a=a*v*(I(1.36)-i)/i;w=w+a;}
 return w+I(-1e-21,1e-21);
}
I ret(I x){return .92+prem*wage(x)/x;}
pair<I,I> sec(I x,I y){
 I v=(y-x)/x; assert(abs(v.l)<.48&&abs(v.h)<.48);
 I a=.36,f=a;
 for(int i=2;i<=70;i++){a=a*v*(I(1.36)-i)/i;f=f+a;}
 // First omitted power is 70, absolute coefficient below one.
 I z=wage(x)/x;
 f=z*(f+I(-2e-21,2e-21));
 return {f,prem*(z-f)/y};
}
struct Price{
 I f,e,r,v,T[2];
 Price(I x,I y){
  auto low=sec(pt(x.h),pt(y.h)),high=sec(pt(x.l),pt(y.l));
  f={low.first.l,high.first.h}; e={low.second.l,high.second.h};
  v=y-x;
  r={ret(pt(y.h)).l,ret(pt(y.l)).h};
  I R(ret(pt(x.h)).l,ret(pt(x.l)).h),g=rt(.96*R);
  T[0]=g; T[1]=g*rt(R/r);
 }
};
struct Market{
 I R,w;
 Market(I x):R(ret(pt(x.h)).l,ret(pt(x.l)).h),w(wage(pt(x.l)).l,wage(pt(x.h)).h){}
 I cash(int i,I b) const{return R*b+w*(i?1.2:.8);}
};
struct Tails{Z q[2][2];};
Tails law[160001];
struct Curve{
 vector<I> a,d,m;
 I cons(I money,bool upper){
  // Locate the last knot certainly passed, for each envelope separately.
  int l=0,h=d.size();
  while(l<h){int j=(l+h)/2; if(m[j].h<=money.l) l=j+1;else h=j;}
  if(!upper){
   // In an ambiguous final knot, evaluate at a smaller cash level
   // so the chord never extrapolates past the right endpoint.
   if(l<(int)m.size()) money=pt(min(money.l,m[l].l));
   if(!l)return money*d[0]/m[0];
   if(l==(int)d.size())return d.back()+mp*(money-m.back());
   return d[l-1]+(money-m[l-1])*(d[l]-d[l-1])/(m[l]-m[l-1]);
  }
  I save=l?a[l-1]:I(0);
  if(l<(int)d.size()){
   // At m above the knot the knot's saving remains feasible.

   double lower=(a[l]-(1-mp)*pt(max(0.,(m[l]-money).h))).l;
   save=pt(max(save.l,lower));
  }
  return money-save;
 }
} curves[2][2],later[2][2];
I cons(int i,I money){
 return {curves[0][i].cons(pt(money.l),false).l,curves[1][i].cons(pt(money.h),true).h};
}
I nextcons(int i,I money){
 I c=cons(i,money);
 return {min(c.l,later[0][i].cons(pt(money.l),false).l),max(c.h,later[1][i].cons(pt(money.h),true).h)};
}
void data(string path,int E){
 ifstream cf(path+"/d"+to_string(E)+".txt"),qf(path+"/q"+to_string(E)+".txt");
 for(auto &c:curves)for(auto &y:c)y=Curve();
 for(int n=0;n<=32000;n++){
  Z a;assert(cf>>a&&a==n*5000000LL);
  for(auto &row:curves)for(auto &y:row){
   Z d;assert(cf>>d&&d>0&&d<200LL*unit);
   I b=I(a)/unit,z=I(d)/unit;
   y.a.push_back(b);y.d.push_back(z);y.m.push_back(b+z);
   if(n)assert(y.m[n].l>y.m[n-1].h);
  }
 }
 for(int n=0;n<=160000;n+=10){
  Z a;assert(qf>>a&&a==n*1000000LL);
  for(int j:{0,1})for(int i:{0,1}){
   Z &q=law[n].q[j][i];
   assert(qf>>q&&q>=0&&q<=mass/2);
   if(!n)assert(q==mass/2);
   else assert(q<=law[n-10].q[j][i]);
   if(j)assert(q>=law[n].q[0][i]);
   if(n==160000)assert(q==0);
  }
 }
}
struct Person{
 I b,c,H,U,V,P[2],ell;
 Person(int i,int n,int m,const Market& now,const Market& future){
  I lo=I(n)/1000,hi=I(m)/1000;
  b={lo.l,hi.h};ell=i?1.2:.8;
  I ml=now.cash(i,lo),mh=now.cash(i,hi),cl=cons(i,ml),ch=cons(i,mh);
  c={cl.l,ch.h};
  I low=pt(ml.l)-cons(i,pt(ml.l)), high=pt(mh.h)-cons(i,pt(mh.h));
  I s(max(0.,low.l),max(0.,high.h));
  // Net saving is Lipschitz from above with constant max(0,(1-mp)R-1).
  I gap=pt(max(0.,((1-mp)*now.R-1).h))*(hi-lo);
  I ym=pt(mh.l)-cons(i,pt(mh.l))-hi-gap,yp=pt(ml.h)-cons(i,pt(ml.h))-lo+gap;
  I dm(max(-hi.h,ym.l),max(-lo.l,yp.h));
  H=sq(1+ms*b);
  U=sq(1+ms*dm/(1+ms*b));V=1-tau*sq(c)/H;
  I l;
  for(int z=0;z<4;z++){
   I mid=pt(s.l)+(pt(s.h)-pt(s.l))*I(z*0.25,(z+1)*0.25);
   mid.l=max(0.,mid.l);
   I alt=nextcons(1,future.cash(1,mid))/nextcons(0,future.cash(0,mid));
   l=z?I(min(l.l,alt.l),max(l.h,alt.h)):alt;
  }
  I a=pt(min(1.5,l.h)),d=pt(max(1.,l.l));
  assert(d.h<=a.l);
  I p=i?.1:.9;
  P[0]=pt(min(1.,((1-p+p*a)/rt(1-p+p*sq(a))).l));
  P[1]=pt(min(1.,((1-p+1.5*p*sq(d))/((1-p+p*sq(d))*rt(1+1.25*p))).l));
 }
};
I k,dk;
int epoch;
int alternatives=0;
double charge(const Person &a,const Price &p){
 I M=p.f*a.ell-p.e*a.b, r=p.r,v=p.v;
 
 double cost=0;
 for(int j:{0,1}){
  I UP=a.U*a.P[j], L=(k+dk)*UP;
  I A=a.U+L,B=r*(hs-a.U-2*L)+hs*p.e*a.V*v*(j?1.:.5);
  I C=k*r*(UP*r-hs*p.T[j])+dk*UP*sq(r);
  I D=-(a.U+2*L)*M,E=2*L*r*M+.5*hs*p.e*a.c*a.V,F=L*sq(M);
  // T[j] stores T_j / r. Cancel the L^2 terms before interval
  // evaluation. N=B+2rL, g=r+q-k*T_j/r, L=(k+dk)UP.
  I q=p.e*a.V*v*(j?1.:.5),N=r*(hs-a.U)+hs*q;
  I g=r+q-k*p.T[j];
  I J=4*hs*a.U*r*(k*(a.P[j]*g-p.T[j])+dk*a.P[j]*g)-sq(N);
  if(J.l<=0||C.l<=0){cerr<<"pivot "<<epoch<<" b "<<a.b.l<<" v "<<v.l<<" j "<<j<<" C "<<C.l<<" J "<<J.l<<endl;abort();}
  if(v.l>0){
   I t=pt(max(0.,(E-(B*D+J*a.b/v)/(2*A)).l));
   E=E-t;F=F-t*a.b/v;
  }
  I D1=4*C*D-2*B*E,F1=4*C*F-sq(E);
  I disc=sq(D1)-4*J*F1;
  if(disc.h<=0)continue;
  I sigma=1.5*v/a.c;I b0=4*J-2*D1*sigma,rad=16*J*(J-D1*sigma+sq(sigma)*F1);
  // Tangency at u/c=1 is cheapest. If needed, take a tangent at
  // theta<1 to (u/c)^2/(1+u/c); this changes both slope and scale.
  I scale=1;
  for(double theta:{.5,.25,.125,.0625}){
   if(b0.l>0&&rad.l>0)break;
   alternatives++;scale=4*I(theta)/sq(1+I(theta));sigma=(1+I(theta)*.5)*v/a.c;
   b0=4*J-2*D1*sigma;rad=16*J*(J-D1*sigma+sq(sigma)*F1);
  }
  if(b0.l<=0||rad.l<=0){cerr<<"rad "<<epoch<<" b "<<a.b.l<<" v "<<v.l<<" j "<<j<<" "<<rad.l<<endl;abort();}
  I t=2*disc/(b0+rt(rad));
  I z=2*a.H*t/(4*C*sq(a.c)*a.c*p.e*hs*tau*S*scale);
  cost=max(cost,z.h);
 }
 return cost;
}
struct Slice{int l,h; Z q;};
// Joint tail quantile intervals indexed by the two conditional laws.
vector<Slice> split(int i,const vector<int>& b){
 vector<Slice> a;
 int l=0,h=0;
 Z x=mass/2;
 while(x>0){
  while(x<=law[b[l+1]].q[0][i])l++;
  while(x<=law[b[h+1]].q[1][i])h++;
  Z y=max(law[b[l+1]].q[0][i],law[b[h+1]].q[1][i]);
  assert(l<=h&&x>y);
  a.push_back({l,h,x-y});x=y;
 }
 return a;
}
struct Band {
 Z s0,s1,lo[97],hi[97];
 Band(string path){
  ifstream f(path+"/band"); Z p;
  assert(f>>s0>>s1>>p);
  assert(861<=s0&&s0<=s1&&s1<=1180&&0<p&&p<1000000000);
  mp=I(p)/unit;
  // d64 and q64 are uniform through the infinite tail. A longer
  // dated trial band may continue to shrink before it becomes constant.
  int length=0;
  for(int j=0;j<=96;j++){
   f>>ws;
   if(f.eof())break;
   assert(f>>lo[j]>>hi[j]);length++;
   assert(-200000000<=lo[j]&&lo[j]<hi[j]&&hi[j]<=200000000);
   if(j)assert(lo[j-1]<=lo[j]&&hi[j]<=hi[j-1]);
  }
  f>>ws;assert(f.eof()&&(length==65||length==97));
  assert(lo[0]<=(s0-1000)*1000000&&hi[0]>=(s1-1000)*1000000);
 }
};
void run(string path,const Band &band,int E,int next,int k0,int delta){
 epoch=E;alternatives=0;
 data(path,next);
 for(int i:{0,1})for(int j:{0,1})later[i][j]=curves[i][j];
 data(path,E);
 int last=max(0,next-E-1);
 k={(I(k0)/1000000).l,(I(k0+delta*last)/1000000).h};
 dk=I(delta)/1000000;
 assert(k.l>0&&(k+dk).h<.014);
 bool lowStock=band.s0<924;
 int nx=lowStock?20:(band.s1>1085?12:8),dy=lowStock?3:4,db=20;
 int miny=min<Z>(965,band.s0),maxy=1229;
 if(lowStock){
  // Tighten the rival lower bound by the below-Ramsey tangent.
  // Upper bound follows by a per-date increment below .08.
  int floor=(E==0?859:E==4?882:E==8?900:E==16?925:E==32?950:963);
  miny=max(miny,floor);
  if(!E) maxy=min<Z>(maxy,band.s1+3*80);
  tau=E==0?.92:E<32?.96:.94;
 }
 I low=1+I(band.lo[E])/unit,high=1+I(band.hi[E])/unit;
 Market future(I(low.l,high.h)); // Includes successor prices by nesting.
 vector<int> b;
 for(int t=0;t<160000;t+=t<20000?db:t<40000?2*db:5*db)b.push_back(t);
 b.push_back(160000);
 vector<Slice> a[2]; for(int i:{0,1})a[i]=split(i,b);
 Wide worst=0;int worstX=-1,worstY=-1;
 for(int ix=0;ix<nx;ix++){
  auto cut=[&](int u){return low+(high-low)*u/nx;};
  I x(cut(ix).l,cut(ix+1).h); Market now(x);
  cout<<"x "<<E<<" "<<ix<<hexfloat<<" "<<x.l<<" "<<x.h<<defaultfloat<<'\n';
  vector<Person> people[2];
  for(int i:{0,1})for(int j=1;j<(int)b.size()&&law[b[j-1]].q[1][i];j++)
   people[i].emplace_back(i,b[j-1],b[j],now,future);
  for(int iy=maxy;iy>miny;iy-=dy){
   I y((I(max(miny,iy-dy))/1000).l,(I(iy)/1000).h);
   if(!ix)cout<<"y "<<E<<" "<<iy<<hexfloat<<" "<<y.l<<" "<<y.h<<defaultfloat<<'\n';
   Price pr(x,y); Wide total=0;
   for(int i:{0,1}){
    vector<Z> costs;
    for(auto &p:people[i]){
     double z=up(charge(p,pr)*1e10); assert(0<=z&&z<1e17);
     costs.push_back(Z(ceil(z)));
    }
    for(auto &q:a[i]){
     assert(q.h<(int)costs.size());
     Z mx=*max_element(costs.begin()+q.l,costs.begin()+q.h+1);
     total+=Wide(q.q)*mx;
    }
   }
   if(total>worst){worst=total;worstX=ix;worstY=iy;}
  }
 }
 assert(worst>0&&worst<Wide(mass)*10000000000LL);
 cout<<"epoch "<<E<<" k "<<k0<<" dk "<<delta<<" max "<<worstX<<" "<<worstY
     <<" alternatives "<<alternatives<<" upper/1e10 "<<Z((worst+mass-1)/mass)<<endl;
}
int main(int argc,char**argv){
 assert((argc==2||argc==3)&&fegetround()==FE_TONEAREST);
 Band band(argv[1]);
 int start[]={0,4,8,16,32,64,64};
 int standard[]={130,90,65,35,12,0},low[]={210,150,110,65,17,0};
 bool lowStock=band.s0<924;
 int high[]={265,210,150,72,14,0};
 bool highStock=!lowStock&&band.s1>1085;
 int k0=lowStock?4300:(highStock?3600:4800);
 int matched=0;
 for(int j=0;j<6;j++){
  int change=lowStock?low[j]:(highStock?high[j]:standard[j]);
  if(argc<3||to_string(start[j])==argv[2]){
   run(argv[1],band,start[j],start[j+1],k0,change);
   matched++;
  }
  k0+=change*(start[j+1]-start[j]);
 }
 assert(k0==(lowStock?8204:(highStock?8300:7144))&&matched==(argc==2?6:1));
}
