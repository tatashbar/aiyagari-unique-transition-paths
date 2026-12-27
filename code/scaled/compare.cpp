// Checker B, normalized difference coordinates. Compile using g++ -O3 -ftrapv -std=c++17 -static.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <string>
#include <sstream>
#include <vector>

using namespace std;

using N=int64_t;
using W=__int128;
constexpr N D=100000000000000LL;
N safe(W a) { if(a<=INT64_MIN || a>INT64_MAX)abort();return N(a); }
N floorq(W a,N b){ if(b<=0)abort();return safe(a/b-(a%b<0)); }
N ceilq(W a,N b){return -floorq(-a,b);}
N dec(string s){
 if(s.empty())abort();
 bool neg=s.front()=='-'; if(neg)s.erase(0,1);
 bool frac=false;int digits=0;
 W a=0;
 for(char c:s){
  if(c=='.'&&!frac){frac=true;continue;}
  if(c<'0'||c>'9')abort();
  a=10*a+(c-'0');
  digits+=frac;
 }
 if(digits>14)abort();
 while(digits++<14)a*=10;
 return safe(neg?-a:a);
}
string fmt(N x) {
 if(x<0)return "-"+fmt(-x);
 return to_string(x/D)+"."+to_string(x%D+D).substr(1);
}
struct I{
 N l,u;
 I():l(0),u(0){}
 I(N a):l(a),u(a){}
 I(N a,N b):l(a),u(b){if(a>b)abort();}
 I operator-()const{return I(-u,-l);}
 I operator+(I y)const{return I(safe(W(l)+y.l),safe(W(u)+y.u));}
 I operator-(I y)const{return *this+-y;}
 I operator*(I y)const{
  auto v=minmax({W(l)*y.l,W(l)*y.u,W(u)*y.l,W(u)*y.u});
  return I(floorq(v.first,D),ceilq(v.second,D));
 }
 I operator/(I y)const{
  if(y.l<=0)abort();
  return I(floorq(W(l)*D,l>=0?y.u:y.l),ceilq(W(u)*D,u>0?y.l:y.u));
 }
 I sq()const{
  N a=max(-l,u),b=max(N(0),max(l,-u));return I(floorq(W(b)*b,D),ceilq(W(a)*a,D));
 }
};
I dbl(I a){return a+a;}
I quad(I a){return dbl(dbl(a));}
N lowerroot(W x){
 if(x<0)abort();
 if(x<2)return N(x);
 W a=W(1)<<62;
 for(;;){W b=(a+x/a)/2;if(b>=a)return safe(a);a=b;}
}
const I one(D),beta(dec(".96")),depr(dec(".92")),R(dec("1.04044"),dec("1.04049"));
const I half(D/2),alpha(dec(".36")),eta(dec(".64"));
I wage(N v) {
 N x=v+D;
 if(x<=0||x>=2*D)abort();
 I rhs=I(x).sq().sq().sq()*x;
 auto pow25=[](N mid){I m(mid),u=m.sq().sq().sq();return u.sq()*u*m;};
 N l=D/2,u=3*D/2;
 if(pow25(l).u>rhs.l||pow25(u).l<rhs.u)abort();
 while(l+1<u){
  N mid=(l+u)/2;
  I z=pow25(mid);
  if(z.u<=rhs.l)l=mid;
  else if(z.l>=rhs.u)u=mid;
  else{
   N delta=1;
   while(pow25(mid-delta).u>rhs.l||pow25(mid+delta).l<rhs.u)delta*=2;
   return I(mid-delta,mid+delta);
  }
 }
 return I(l,u);
}
struct Secants {
 I f,e,r;
 Secants(N v){
  I w=wage(v),p=w/(one+v);
  r=depr+(R-depr)*p;
  f=v>0?(w-one)/v:v<0?(one-w)/(-v):alpha;
  e=(R-depr)*(v>0?(one-p)/v:v<0?(p-one)/(-v):eta);
 }
};
struct Price {
 I v,f,e,r,h,tau,drift;
 Price(N a,N b,N c,N d,N t,N T,N d0=0):v(a,b),h(c,d),tau(t,T),drift(d0) {
  Secants low(b),high(a);
  f={low.f.l,high.f.u}; e={low.e.l,high.e.u}; r={low.r.l,high.r.u};
  if(min({c,t,e.l,r.l})<=0)abort();
 }
};
struct Table {
 vector<N> a;vector<N> s[2];
 void load(string file,bool high){
  ifstream in(file);
  string A,f[4];
  while(in>>A){
   for(auto& x:f)if(!(in>>x))abort();
   N x=dec(A);if(x%100000!=0)abort();
   a.push_back(x);
   for(int i=0;i<2;i++){
    N y=x/100000*(high?104049:104044)+(4+2*i)*D/5-dec(f[i+(high?0:2)]);
    if(y<0)abort();
    s[i].push_back(y);
   }
  }
  if(!in.eof()||a.size()<2||a.front()!=0||a.back()<140*D||!is_sorted(a.begin(),a.end()))abort();
 }
 N saving(int i,N b,bool upper) const {
  auto k=upper_bound(a.begin(),a.end(),b)-a.begin();
  if(k==0||k>=int(a.size()))abort();
  W y=W(s[i][k]-s[i][k-1])*(b-a[k-1]);
  return s[i][k-1]+(upper?ceilq:floorq)(y,a[k]-a[k-1]);
 }
};
Table tab[2];
I save(int i,N b){return I(tab[0].saving(i,b,false),tab[1].saving(i,b,true));}
I con(int i,N b){return R*b+(4+2*i)*D/5-save(i,b);}
I con(int i,I b){return I(con(i,b.l).l,con(i,b.u).u);}
constexpr int nbin=14000;
constexpr N step=D/100;
using KTable=array<array<N,2>,nbin+1>;
KTable ktab,gtab;
bool haszero=false;
N slope,zmax,tshift,tatom,theta0=2*step;
I d(3*D/4);
string price_path;
struct Asset {
 I U,H,c,k,P,Y,b,slack,bp,delta,G,Gp; bool lowzero,atom;
 Asset(int i,int j):Y((4+2*i)*D/5),b(j==nbin?I(0):I(j*step,(j+1)*step)){
  H=one+I(slope)*b;
  k=ktab[j][i]; G=gtab[j][i];
  auto low=save(i,b.l),high=save(i,b.u);
  bp=I(low.l,high.u);
  if(bp.l<0||bp.u>140*D)abort();
  c=con(i,b);
  I p((9-8*i)*D/10),q=one-p;
  atom=(j==nbin);
  lowzero=(i==0&&(j==0||atom));
  if(bp.l==0){
   I phi=beta*R*c*(p/con(0,N(0))+q/con(1,N(0)));
   if(lowzero&&phi.u>=D)abort();
   if(phi.u<D){
    bp=I(0);
    c=R*b+Y;
    phi=beta*R*c*(p/con(0,N(0))+q/con(1,N(0)));
    if(phi.u>=D)abort();
   }
   slack=I(max(N(0),D-phi.u),max(N(0),D-phi.l));
  } else if(lowzero)abort();
  delta=bp.u?I(high.l-b.u,low.u-b.l):-b;
  U=one+I(slope)*delta/H;
  auto eg=[&](int n){
   auto calc=[&](I J){return (p*J*gtab[n][0]+q*gtab[n][1])/(p*J+q);};
   I u=calc(one),v=calc(I(3*D/2));return I(min(u.l,v.l),max(u.u,v.u));
  };
  int jl=max(0,int((bp.l-1)/step)),jr=min(nbin-1,int(bp.u/step));
  int init=(bp.l==0&&haszero)?nbin:jl;
  auto kmin=ktab[init]; Gp=eg(init);
  if(bp.u>0 || !haszero)for(int o=jl;o<=jr;o++){
   for(int r=0;r<2;r++)kmin[r]=min(kmin[r],ktab[o][r]);
   I g=eg(o);
   Gp=I(min(Gp.l,g.l),max(Gp.u,g.u));
  }
  I l=con(1,bp)/con(0,bp);
  N candidate=INT64_MAX;
  for(I x:{I(l.l),I(l.u)})for(I J:{I(bp.u<=10*D?dec("1.016"):dec("1.006")),I(3*D/2)}){
   I Q=(p*x*J*kmin[0]+q*kmin[1])/(beta.sq()*(q+p*x)*(q+p*J));
   candidate=min(candidate,Q.l);
  }
  if(bp.u>0){
   I theta=d*theta0;
   I cutoff=(one-theta*max(-Gp.l,Gp.u)/beta)*c/(one+theta)/bp.u;
   candidate=min(candidate,cutoff.l);
  }
  if(candidate<=0)abort();
  P=candidate;
 }
};
N get_cap(const Asset& a,I v,N t){
 if(!a.slack.u)return a.P.l;
 I reserve=I(t)*v;
 N out=INT64_MAX;
 for(N z:{a.slack.l,a.slack.u}){
  I free=I(dec(".7"))*z-reserve;
  if(free.l<0)return -1;
  I val=a.P+I(z)*(one/(24*D)-a.P)+free/zmax;
  out=min(out,val.l);
 }
 return out;
}
N root_fee(I a,I b,I c) {
 // -a*x^2+b*x-c >=0. Return upper bound for smaller root.
 if(c.u<=0)return 0;
 if(b.l<=0||a.u<0)return -1;
 W det=W(b.l)*b.l-4*W(a.u)*c.u;
 if(det<0)return -1;
 N z=ceilq(2*W(c.u)*D,safe(W(b.l)+lowerroot(det)));
 if(W(2)*a.u*z>W(D)*b.l)return -1;
 return z;
}
struct Fees {
 N f0=0,lo=INT64_MAX,hi=INT64_MIN,f2=0,date=0;
};
N minC=INT64_MAX;
I theta=I(-D,D)*d*theta0;
int check(const Asset& a,const Price& p,Fees& fee){
 I h=p.h,r=p.r,v=p.v,e=p.e,U=a.U,c=a.c,H=a.H;
 I M=(p.f*a.Y-e*a.b)/c, A=((r-d)*a.b-d*a.delta)/c;
 N shift=a.lowzero?(a.atom?tatom:tshift):0;
 I t=I(shift)/c;
 I P=get_cap(a,v,shift);
 if(P.l<=0)return 1;
 I k=a.k*(one-p.drift*v.sq());
 if(k.l<0)abort();
 I T=h*e*(one-p.tau*c/H);
 I W=T*v;
 I V=one+P;
 I B0=r*(h-U*(one+dbl(P)));
 I C=r.sq()*(h*(P-k*V/beta)-(U-h).sq()/quad(U))/V
    -e*v*h*(r*k/beta+(one-p.tau*c/H)*(dbl(B0)+W)/quad(U*V));
 minC=min(minC,C.l);
 if(C.l<=0)return 2;
 I J0=(h-U+dbl(h*P))/dbl(V), J1=(one+dbl(P))/dbl(V);
 I J=r*J0+W*J1;
 I R0=(r*(h+U)+W)/dbl(V);
 I Jz=-(B0+W)/dbl(U*V);
 I M0=M-t;
 I F=U/quad(V);
 I B=A-d*a.Gp/beta;
 I Dv=T+J*M+R0*t;
 // Keep the v-dependence together in the small difference Dt.
 I Astat=((R-d)*a.b-d*a.delta)/c;
 I dg=d*a.Gp/beta;
 I Dt=r*(J0*(Astat-dg)+h*(dg-a.G/beta))
       +e*v*(h*(one-p.tau*c/H)*(J1*B+dg)-r*J0*a.b/c);
 // f0/H: eliminate the v^2 deficit
 I av=v.sq()*(one/quad(U*V)+Jz.sq()/quad(C));
 I bv=one+v*(M-M0/dbl(V)-Dv*Jz/dbl(C));
 I cv=F*M0.sq()+Dv.sq()/quad(C);
 N upper=root_fee(av,bv,cv);
 if(upper<0)return 3;
 I gain=v*upper;
 I M1=M0+gain/U,D1=Dv+Jz*gain;
 I L0=gain*A-dbl(F*M1*B),Q0=M-M1/dbl(V);
 I L=L0-D1*Dt/dbl(C);
 I Q=Q0-D1*Jz/dbl(C);
 I denominator=one+Q*v;
 N f2=-1;
 if(denominator.l>0){
  I z=-L*v/denominator,step2=theta/denominator;
  I B1=B+z/U,D2=(Dt*(one+v*Q0)-v*Jz*L0)/denominator;
  I at=step2.sq()*(one/quad(U*V)+Jz.sq()/quad(C));
  I bt=one+step2*(A-B1/dbl(V)-D2*Jz/dbl(C));
  I ct=F*B1.sq()-A*z+D2.sq()/quad(C);
  f2=root_fee(at,bt,ct);
 }
 I signedbound,second;
 if(f2<0){
  I lift=c/dec(".7");
  signedbound=-L*I(0,lift.u)*H;
  second=(F*B.sq()+Dt.sq()/quad(C))*lift*H;
 }else{
  I f1=-(L+Q*theta*f2)/denominator;
  signedbound=H*f1;
  second=H*f2;
 }
 fee.f0=max(fee.f0,(H*upper).u);
 fee.lo=min(fee.lo,signedbound.l); fee.hi=max(fee.hi,signedbound.u);
 fee.f2=max(fee.f2,second.u);
 if(v.l<=theta0 && v.u>=-theta0){
  I v0(max(v.l,-theta0),min(v.u,theta0));
  I a0=v0.sq()/quad(U*V);
  I b0=one+v0*(M+A-(M0+B)/dbl(V));
  I c0=F*(M0+B).sq();
  N init=root_fee(a0,b0,c0);
  if(init<0)return 6;
  fee.date=max(fee.date,(H*init).u);
 }
 return 0;
}
void loadcoeff(const char* path,KTable& data,bool isk){
 ifstream in(path);
 for(int n=0;n<nbin;n++)
 for(N& x:data[n]){if(!(in>>x)||abs(x)>1000000000000LL||(isk&&x<=0))abort();x*=100;}
 N a,b;
 if(in>>a>>b){
  if(max(abs(a),abs(b))>1000000000000LL||(isk&&min(a,b)<=0))abort();
  if(isk)haszero=true;
  data[nbin]={100*a,100*b};
 }else data[nbin]=data[0];
}
int main(int argc,char** argv){
 if(argc==12){d=I(dec(argv[11]));argc--;}
 if(argc==11){theta0=dec(argv[10]);theta=I(-D,D)*d*theta0;argc--;}if(argc<8 || argc>10){cerr<<"usage: ./compare stationary_dir k_file G_file prices_file slope output_file Zmax [t [t_atom]]\n";return 2;}
 tab[0].load(string(argv[1])+"/R104044.txt",false);
 tab[1].load(string(argv[1])+"/R104049.txt",true);
 loadcoeff(argv[2],ktab,true);loadcoeff(argv[3],gtab,false);
 ifstream pf(argv[4]);vector<Price> prices;
 string line;
 while(getline(pf,line)){
   istringstream row(line);
   string text;
   vector<N> values;
   while(row>>text)values.push_back(dec(text));
   if(values.empty())continue;
   if(values.size()==6)values.push_back(0);
   if(values.size()!=7)abort();
   prices.emplace_back(values[0],values[1],values[2],values[3],values[4],values[5],values[6]);
 }
 zmax=dec(argv[7]); tshift=argc>=9?dec(argv[8]):0;
 tatom=argc>=10?dec(argv[9]):tshift;
 if(zmax<=0)abort();
 if(!pf.eof()||prices.empty())abort();
 slope=dec(argv[5]);
 ofstream out(argv[6]);
 long long fail=0;
 int rows=nbin+int(haszero);
 for(int j=0;j<rows;j++){
  Fees f[2];
  for(int i=0;i<2;i++){
   Asset a(i,j);
   for(auto& p:prices){
    int err=check(a,p,f[i]);
    if(err&&++fail<=10)cerr<<"FAIL at j="<<j<<" i="<<i<<" v="<<fmt(p.v.l)<<" step="<<err<<"\n";
   }
  }
  if(f[0].lo==INT64_MAX||f[1].lo==INT64_MAX){out<<"FAIL\n";continue;}
  for(auto m:{&Fees::f0,&Fees::lo,&Fees::hi,&Fees::f2,&Fees::date})
   for(auto& q:f)out<<(m==&Fees::lo?floorq(q.*m,100):ceilq(q.*m,100))<<' ';
  out<<'\n';
 }
 if(!out)abort();
 cout<<(fail?"FAIL":"PASS")<<" B minimum normalized pivot "<<fmt(minC)<<", failed boxes "<<fail<<" of "<<2*rows*prices.size()<<"\n";
 return fail>0;
}
