// Dated gamma-three ICX competitor check, independent method B.
#include <bits/stdc++.h>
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
constexpr double floorAbs=1e-22;
// In round-to-nearest every elementary result is widened by >10 ulps
// or by an absolute floor. Stored decimal constants are widened too.
double down(double x){assert(isfinite(x));return x-(1e-14*abs(x)+floorAbs);}
double up(double x){assert(isfinite(x));return x+(1e-14*abs(x)+floorAbs);}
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


const I prem(.11734767519,.11734767801),S=I(.5625)/prem;
I tau=.870,ms=.037,mp,k,dk;
I cube(I a){return a*a*a;}
I root(I a){
 assert(a.l>0);
 I b(cbrt(a.l)*(1.-1e-12),cbrt(a.h)*(1.+1e-12));
 assert(cube(pt(b.l)).h<=a.l&&cube(pt(b.h)).l>=a.h);
 return b;
}
I wage(I x){
 // generalized binomial series; terms beyond 68 bounded by .41^69/.59
 I v=x-1;assert(abs(v.l)<.41&&abs(v.h)<.41);
 I a=1,w=1;
 for(int i=1;i<=68;i++){a=a*v*(I(1.36)-i)/i;w=w+a;}
 return w+I(-1e-21,1e-21);
}
I ret(I x){return .92+prem*wage(x)/x;}
pair<I,I> sec(I x,I y){
 I v=(y-x)/x; assert(abs(v.l)<.52&&abs(v.h)<.52);
 I a=.36,f=a;
 for(int i=2;i<=88;i++){a=a*v*(I(1.36)-i)/i;f=f+a;}
 // First omitted power is 88, absolute coefficient below one.
 I z=wage(x)/x;
 f=z*(f+I(-2e-21,2e-21));
 return {f,prem*(z-f)/y};
}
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
const double INF=1e20;
double quad(double a,I b,I c,double l,double h){
 double m=(sq(I(l))*a+I(l)*b+c).l;
 if(h<INF)m=std::min(m,(sq(I(h))*a+I(h)*b+c).l);
 else assert(a>0);
 if(a>0 && (I(2)*a*l+b).l<=0 && (h==INF||(I(2)*a*h+b).h>=0))
  m=std::min(m,(c-sq(b)/(I(4)*a)).l);
 return m;
}
double box(double a,double b,double c,double d,double e,double f,double l,double h,double t){
 assert(a>0&&l>=0&&h>=l&&t>=0&&h<=INF&&t<=INF);
 I det=I(4)*a*c-sq(I(b));
 assert(t!=INF||h!=INF||det.l>0);
 assert(t!=INF||c>0);
 double m=quad(a,e*I(0)+d,f,l,h);
 if(t<INF)m=std::min(m,quad(a,I(b)*t+d,I(c)*sq(I(t))+I(e)*t+f,l,h));
 m=std::min(m,quad(c,I(b)*l+e,I(a)*sq(I(l))+I(d)*l+f,0,t));
 if(h<INF)m=std::min(m,quad(c,I(b)*h+e,I(a)*sq(I(h))+I(d)*h+f,0,t));
 if(det.h>0){
  assert(det.l>0);
  I z=(I(b)*e-I(2)*c*d)/det,q=(I(b)*d-I(2)*a*e)/det;
  if(z.h>=l&&(h==INF||z.l<=h)&&q.h>=0&&(t==INF||q.l<=t))
   m=std::min(m,(I(f)+(I(d)*z+I(e)*q)/2).l);
 }
 return m;
}
struct Trip{I a,b,c;};
struct Dcell{bool hi;I d,sc,sm,eta,del;};
I mean3(Trip m,const Dcell& y){
 if(y.hi)std::swap(m.a,m.c);
 I u=y.d;
 auto point=[&](I x){return (m.a+m.b*x+m.c*sq(x))/(I(1)+x+sq(x));};
 I v=point(I(u.l)),w=point(I(u.h));
 I mid=(m.a+m.b*(I(u.l)+u.h)/2+m.c*I(u.l)*u.h)/(I(1)+(I(u.l)+u.h)/2+I(u.l)*u.h);
 return {std::min({v.l,w.l,mid.l}),std::max({v.h,w.h,mid.h})};
}
struct Price{
 I f,e,r,v,w,h;
 Trip T;
 int sign;
 Price(I x,I shift,int s):v(shift),sign(s){
  I y=x+v;
  auto ll=sec(pt(x.h),pt(y.h)),uu=sec(pt(x.l),pt(y.l));
  f=I(ll.first.l,uu.first.h);e=I(ll.second.l,uu.second.h);
  r=I(ret(pt(y.h)).l,ret(pt(y.l)).h);
  w=I(wage(pt(y.l)).l,wage(pt(y.h)).h);
  I R(ret(pt(x.h)).l,ret(pt(x.l)).h),G=root(.96*R),t=root(R/r);
  T={G,G*t,G*sq(t)};
  h=v.h<.035?.999:(v.h<.16?1.0015:1.006);
 }
};
struct Person{
 I b,c,H,U,V,ell;
 Trip P[2];
 int state;
 double slack;
 Person(int i,int n,int m,const Market& now,const Market& future):state(i){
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
  slack=0;
  I d0=curves[0][i].d[0];
  if(mh.h<d0.l){
   c=I(ml.l,mh.h);s=pt(0);dm=-b;
   slack=max(0.,(1/cube(c)-1/cube(d0)).l);
  }
  H=cube(1+ms*b);
  U=cube(1+ms*dm/(1+ms*b));
  if(!s.h)U=1/H;
  V=1-tau*cube(c)/H;
  I l;
  for(int z=0;z<6;z++){
   I mid=pt(s.l)+(pt(s.h)-pt(s.l))*I(z,z+1)/6;
   mid.l=max(0.,mid.l);
   I a=cons(1,future.cash(1,mid))/cons(0,future.cash(0,mid));
   l=z?I(min(l.l,a.l),max(l.h,a.h)):a;
  }
  I p=i?.1:.9;
  I loL=pt(max(1.,l.l)),hiL=pt(min(up(1.38),l.h));
  assert(loL.h<=hiL.l);
  for(int z=0;z<2;z++){
    I J=z?1.38:1;
    auto val=[&](I L,int j){
       I r=root(1-p+p*cube(L)),q=root(1-p+p*cube(J));
       I a=1,t=1;
       for(int f=1;f<=4;f++){
          a=a*(f<=j?L:J);t=t*(f<=j?r:q);
       }
       return (1-p+p*a)/t;
    };
    auto coefficient=[&](int j){return pt(min(val(loL,j).l,val(hiL,j).l));};
    P[z]={coefficient(1),coefficient(2),coefficient(3)};
  }
 }
};
constexpr int MAXDEPTH=10;
struct Bound{
 const Price &p;
 const Person &a;
 I h,M,t,r,G0,inv,q;
 double theta;
 double cost=0;
 Bound(const Person& u,const Price& v):p(v),a(u){
  h=p.h;M=p.f*a.ell-p.e*a.b;t=p.sign>0?p.v:-p.v;r=p.r;
  theta=0;
  if(a.slack>0&&a.V.l>0){
   theta=p.sign>0?1:min(1.,(.37*pt(a.slack)*a.U*r*cube(a.c)/(h*p.e*a.V*pt(t.h))).l);
  }
  q=h*p.e*a.V;
  G0=q*a.c;
  inv=a.H/(sq(sq(a.c))*h*p.e*tau*S);
 }
 void estimate(bool hi,double l,double u,int depth){
  I d(l,u),s=hi?d:pt(1.),m=hi?pt(1.):d;
  I inc=a.c*m;
  if((inc-.783*s).h<0)return;
  I top1=(inc-(a.state?.954:.783)*s)/(a.state?.0311:.044)-a.b*s;
  I top2=(inc-(a.state?1.008:.969)*s)/.025-a.b*s;
  I base=(inc-p.w*a.ell*s)/r-a.b*s;
  double bot=max((-a.b*s).l,base.l),cap=max(top1.h,top2.h);
  if(bot>cap)return;
  Dcell cell{hi,d,s,m,I(),I()};
  I P=pt(min(mean3(a.P[0],cell).l,mean3(a.P[1],cell).l));
  I T=mean3(p.T,cell);
  I UP=a.U*P, L=(k+dk)*UP;
  I eta=mean3({I(1)/3,I(2)/3,I(1)},cell);
  I ge=G0*mean3({pt(0),pt(0),pt(1)},cell)*m;
  // ge = he c V eta d^3/N for the unreflected ratio.
  I A=a.U+L,B=r*(h-a.U-2*L)+(1-pt(theta))*q*p.v*eta;
  I C=r*(k*(UP*r-h*T)+dk*UP*r);
  I D=-(a.U+2*L)*M*s+pt(theta)*ge/r;
  I E=(2*L*r*M+(1-pt(theta))*G0/3)*s;
  I F=L*sq(M)*sq(s)-pt(theta)*ge*M*s/r;
  I z=a.c*(1-d);
  double zl=max(0.,(z/pt(t.h)).l),zh=t.l>0?(z/pt(t.l)).h:INF;
  int yz=p.sign*(hi?1:-1);
  double bad=0;
  for(int xx:{-1,1}){
   int xq=xx*p.sign;
   double xlo=xx==1?bot:-cap,xhi=xx==1?cap:-bot;
   if(xhi<0)continue;
   double floor=max(0.,(pt(xlo)/pt(t.h)).l),ceil=t.l>0?(pt(xhi)/pt(t.l)).h:INF;
   if(ceil<floor)continue;
   double b=yz*xq>0?B.l:-B.h;
   if(t.l<=0&&(4*pt(A.l)*pt(C.l)-sq(pt(b))).l<=0){bad=INF;break;}
   I y1=yz>0?D:-D,x1=xq>0?E:-E;
   // Shift the x rectangle before minimizing its coefficientwise bound.
   double lower=box(A.l,b,C.l,(pt(y1.l)+pt(b)*pt(floor)).l,
      (pt(x1.l)+2*pt(C.l)*pt(floor)).l,
      (pt(F.l)+pt(x1.l)*pt(floor)+pt(C.l)*sq(pt(floor))).l,
      zl,zh,ceil==INF?INF:up(ceil-floor));
   bad=max(bad,-lower);
  }
  if(!bad)return;
  double amt=bad>=INF||!l?INF:(pt(bad)*inv*(1+d+sq(d))/(hi?d:cube(d))).h;
  if(amt<=cost)return;
  if(depth>=MAXDEPTH){
    if(amt>=INF){cerr<<"bad b "<<a.b.l<<" i "<<a.state<<" d "<<l<<" hi "<<hi<<" v "<<p.v.l<<" "<<p.v.h<<endl;abort();}
    cost=amt;return;
  }
  double mid=.5*(l+u);
  estimate(hi,mid,u,depth+1);
  estimate(hi,l,mid,depth+1);
 }
 Z charge(){
   estimate(false,0.,1.,0);estimate(true,0.,1.,0);
   double z=up(cost*1e9);
   assert(z>=0&&z<1e16);return Z(ceil(z));
 }
};
struct Band{
 vector<Z> low,high;
 Band(string path){
  ifstream f(path+"/band");
  Z a,b,p;assert(f>>a>>b>>p);assert(a==984&&b==1016&&p>0);
  mp=I(p)/unit;
  for(int j=0;j<=96;j++){
   Z l,h;assert(f>>l>>h&&l<h&&l>=-30000000&&h<=30000000);
   low.push_back(l);high.push_back(h);
  }
 }
};
int nx=2,dv=10;
void run(string path,const Band& band,int epoch,int next,int K,int Dk){
 data(path,epoch);
 k=I((I(K)/1e6).l,(I(K+Dk*max(0,next-epoch-1))/1e6).h);
 dk=I(Dk)/1e6;
 assert(k.l>0&&(k+dk).h<.011);
 I low=1+I(*min_element(band.low.begin()+epoch,band.low.begin()+next+1))/unit;
 I high=1+I(*max_element(band.high.begin()+epoch,band.high.begin()+next+1))/unit;
 Market future(I(low.l,high.h));
 vector<int> b={0,10};
 for(int t=50;t<160000;t+=t<20000?50:t<40000?150:400)b.push_back(t);
 b.push_back(160000);
 vector<Slice> slices[2];for(int i:{0,1})slices[i]=split(i,b);
 Wide worst=0;int worstX=0,worstV=0;
 for(int ix=0;ix<nx;ix++){
  auto cut=[&](int u){return low+(high-low)*u/nx;};
  I x(cut(ix).l,cut(ix+1).h);Market now(x);
  cout<<"x "<<epoch<<" "<<ix<<" "<<hexfloat<<x.l<<" "<<x.h<<defaultfloat<<endl;
  vector<Person> B[2];
  for(int i:{0,1})for(size_t j=1;j<b.size()&&law[b[j-1]].q[1][i];j++)
    B[i].emplace_back(i,b[j-1],b[j],now,future);
  for(int t=-100;t<400;t+=dv){
    I v((I(t)/1000).l,(I(t+dv)/1000).h);
    if((x+v).h<.944-1e-10||(x+v).l>1.343+1e-10)continue;
    if(t==0)v.l=0;
    if(t+dv==0)v.h=0;
    assert(t>=0||t+dv<=0);
    Price pr(x,v,t>=0?1:-1);Wide total=0;
    for(int i:{0,1}){
      vector<Z> fee;
      for(auto& a:B[i])fee.push_back(Bound(a,pr).charge());
      for(auto slice:slices[i]){
        assert(slice.h<(int)fee.size());
        total+=Wide(slice.q)*(*max_element(fee.begin()+slice.l,fee.begin()+slice.h+1));
      }
    }
    Z ceil=(total+mass-1)/mass;
    cout<<"v "<<epoch<<" "<<ix<<" "<<t<<" "<<hexfloat<<v.l<<" "<<v.h<<defaultfloat<<" "<<ceil<<'\n';
    if(total>worst){worst=total;worstX=ix;worstV=t;}
  }
 }
 cout<<"epoch "<<epoch<<" k "<<K<<" dk "<<Dk<<" max "<<worstX<<" "<<worstV<<" upper/1e9 "<<Z((worst+mass-1)/mass)<<endl;
 assert(worst>0&&worst<Wide(mass)*unit);
}
int main(int argc,char**argv){
 assert(argc>=2&&fegetround()==FE_TONEAREST);
 Band band(argv[1]);
 if(argc>=4)nx=stoi(argv[3]);
 if(argc>=5)dv=stoi(argv[4]);
 assert(nx>0&&dv>0&&100%dv==0&&dv<=10);
 int st[]={0,4,8,16,32,64,96,96},inc[]={70,55,40,26,12,6,0};
 int K=5500,done=0;
 for(int j=0;j<7;j++){
   if(argc==2||stoi(argv[2])==st[j]){run(argv[1],band,st[j],st[j+1],K,inc[j]);done++;}
   K+=inc[j]*(st[j+1]-st[j]);
 }
 assert(done>0);
}
