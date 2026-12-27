// Independent energy checker A. No floating arithmetic.
// Build with g++ -std=c++20 -O3 -ftrapv -static energy.cpp -o energy
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <map>
#include <cstdlib>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using N = int64_t;
using Z = __int128;
constexpr int BITS=47;
constexpr N ONE=N(1)<<BITS, TAB=100000000000000LL, SCALE=1000000000000LL;
N cast(Z n){assert(n<=INT64_MAX && n>=-INT64_MAX); return N(n);}
N floorq(Z n,Z d){assert(d>0);return cast(n/d-(n%d<0));}
N ceilq(Z n,Z d){return -floorq(-n,d);}
struct I {
 N l,h;
 I(N a=0):l(cast(Z(a)*ONE)),h(l){}
 I(N a,N b):l(a),h(b){assert(l<=h);}
 I left()const{return {l,l};}
 I right()const{return {h,h};}
 friend I operator-(I a){return {-a.h,-a.l};}
 friend I operator+(I a,I b){return {cast(a.l+Z(b.l)),cast(a.h+Z(b.h))};}
 friend I operator-(I a,I b){return a+-b;}
 friend I operator*(I a,I b){
  Z w=Z(a.l)*b.l,x=Z(a.l)*b.h,y=Z(a.h)*b.l,z=Z(a.h)*b.h;
  return {cast(min({w,x,y,z})>>BITS),cast(-((-max({w,x,y,z}))>>BITS))};
 }
 friend I operator/(I a,I b){
  assert(b.l>0);
  return {floorq(Z(a.l)*ONE,a.l>=0?b.h:b.l),ceilq(Z(a.h)*ONE,a.h>=0?b.l:b.h)};
 }
};
I sq(I a){I p=a*a;return {max<N>(0,p.l),p.h};}
I frac(N n,N d){return {floorq(Z(n)*ONE,d),ceilq(Z(n)*ONE,d)};}
I hull(I a,I b){return {a.l,b.h};}
N parse(string s){
 bool neg=s.at(0)=='-';if(neg)s.erase(0,1);
 size_t i=s.find('.');if(i==string::npos)i=s.size();else s.erase(i,1);
 assert(s.size()<=i+14 && i<=3);
 s.append(i+14-s.size(),'0');N x=0;
 for(char c:s){assert('0'<=c&&c<='9');x=10*x+c-'0';}
 return neg?-x:x;
}
I at(string s){return frac(parse(s),TAB);}
N root(Z t){
 assert(t>=0); N a=0,b=INT64_MAX;
 while(b-a>1){N m=a+(b-a)/2; if(Z(m)*m<=t)a=m;else b=m;}return a;
}
I power(I x,int n){I y=1;for(;n;n>>=1){if(n%2)y=y*x;if(n>1)x=sq(x);}return y;}
I wage(I x){
 I w=power(x,9);N lo=ONE/2,hi=ONE+ONE/4;
 assert(power({lo,lo},25).h<=w.l&&power({hi,hi},25).l>=w.h);
 while(hi-lo>1){
  N m=(lo+hi)/2;I y=power({m,m},25);
  if(y.h<=w.l)lo=m;else if(y.l>=w.h)hi=m;
  else{
   N a=m,b=m;
   while(power({a,a},25).h>w.l)--a;
   while(power({b,b},25).l<w.h)++b;
   return {a,b};
  }
 }
 return {lo,hi};
}
const I beta=at(".96"),d=at(".92"),R=hull(at("1.04044"),at("1.04049")),L[2]={at(".8"),at("1.2")};
struct Sec {I e,f,r;};
Sec sec(N t){
 I v=frac(t,TAB),x=1+v,w=wage(x),e=at(".64"),f=at(".36");
 if(t){
  e=(t>0?1-w/x:w/x-1)/(t>0?v:-v);
  f=(t>0?w-1:1-w)/(t>0?v:-v);
 }
 return {(R-d)*e,f,d+(R-d)*w/x};
}
struct Price {I v,e,f,r,h,tau;};
vector<Price> prices;
void readprice(string file){
 ifstream in(file);assert(in);
 string s;
 while(in>>s){
  N a=parse(s);assert(in>>s);N b=parse(s);
  assert(a<=b);Sec low=sec(b),high=sec(a);
  string l,u,m,n;assert(in>>l>>u>>m>>n);
  I h=hull(at(l),at(u)),tau=hull(at(m),at(n));
  assert(h.l>0&&tau.l>0);
  prices.push_back({hull(frac(a,TAB),frac(b,TAB)),hull(low.e,high.e),hull(low.f,high.f),hull(low.r,high.r),h,tau});
 }
 assert(in.eof()&&!prices.empty());
}
struct Table {
 vector<N> b,cs[2]; N rate;
 void load(string file,N r,int col){
  rate=r;ifstream in(file);assert(in);
  array<string,5> row;
  while(in>>row[0]){
   for(int k=1;k<5;k++)assert(in>>row[k]);
   N x=parse(row[0]);assert(b.empty()||x>b.back()); b.push_back(x);
   for(int i=0;i<2;i++)cs[i].push_back(parse(row[col+i]));
  }
  assert(in.eof()&&b.front()==0&&b.back()==400*TAB);
 }
 N saving(int i,N x,bool upper)const{
  size_t j=upper_bound(b.begin(),b.end(),x)-b.begin()-1;
  assert(j+1<b.size()&&b[j]<=x&&x<=b[j+1]);
  N r=b[j+1]-b[j]; Z u=Z(cs[i][j])*(b[j+1]-x)+Z(cs[i][j+1])*(x-b[j]);
  N income=(4+2*i)*(TAB/5);
  return income+(upper?ceilq(Z(rate)*x,100000)-floorq(u,r):floorq(Z(rate)*x,100000)-ceilq(u,r));
 }
};
Table tab[2];
struct Endpoint{N l,u;I c;};
Endpoint endpoint(int i,N a){
 N l=max<N>(0,tab[0].saving(i,a,false)),u=min<N>(140*TAB,tab[1].saving(i,a,true));
 assert(l<=u);
 I c=R*frac(a,TAB)+L[i]-hull(frac(l,TAB),frac(u,TAB));
 return {l,u,c};
}
constexpr int NB=14000;
I K[2][NB+1];
void readk(const string& file){
 ifstream in(file);assert(in);
 for(int t=0;t<=NB;t++)for(int i=0;i<2;i++){
  N k;assert(in>>k);assert(k>0);K[i][t]=frac(k,SCALE);
 }
 in>>ws;assert(in.eof());
}
I pmin(I k0,I k1,I ell,I J,I p){
 I val=1;
 for(I l:{ell.left(),ell.right()})for(I j:{J.left(),J.right()}){
   I z=(p*l*j*k0+(1-p)*k1)/(sq(beta)*(1+p*(l-1))*(1+p*(j-1)));
   if(z.l<val.l)val=z.left();
 }
 return val;
}
I Zmax,extra,ratio_d=at(".75"),radius=at(".02"),later;
I GG[2][NB+1];
void readg(string file){
 ifstream in(file);assert(in);
 for(int j=0;j<=NB;j++)for(int i=0;i<2;i++){N v;assert(in>>v);GG[i][j]=frac(v,SCALE);}
 in>>ws;assert(in.eof());
}
I range(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
I amag(I a){return {0,max(-a.l,a.h)};}

struct Bin {
 I b,c,H,U,P,k,y,phi,G,EG,Bp;
 bool strict;
 Bin(int i,int n,I g){
  N a=n<NB?n*(TAB/100):0,u=n<NB?a+(TAB/100):0;b=hull(frac(a,TAB),frac(u,TAB));
  y=L[i];k=K[i][n];
  auto s=endpoint(i,a),t=endpoint(i,u);
  c=hull(s.c,t.c);assert(c.l>0);
  H=1+g*b;U=1+g*hull(frac(t.l-u,TAB),frac(s.u-a,TAB))/H;
  N lo=s.l,hi=t.u;
  I f=hull(endpoint(0,lo).c,endpoint(0,hi).c),h=hull(endpoint(1,lo).c,endpoint(1,hi).c);
  I ell=h/f;ell.l=max(ONE,ell.l);
  int j0=max<N>(0,ceilq(lo,TAB/100)-1),j1=min<N>(NB-1,hi/(TAB/100));
  I kl=1,kh=1;
  assert(j0<=j1);
  for(int j=j0;j<=j1;j++){
   if(K[0][j].l<kl.l)kl=K[0][j].left();
   if(K[1][j].l<kh.l)kh=K[1][j].left();
  }
  I p=frac(9-8*i,10);
  G=GG[i][n];
  auto expected=[&](int j){
    I val=p*GG[0][j]+(1-p)*GG[1][j];
    I tilted=(p*at("1.5")*GG[0][j]+(1-p)*GG[1][j])/(1+p/2);
    return range(val,tilted);
  };
  EG=expected(j0);
  for(int j=j0+1;j<=j1;j++)EG=range(EG,expected(j));
  Bp=hull(frac(lo,TAB),frac(hi,TAB));
  if(lo==0){
   EG=range(EG,expected(NB));
   if(K[0][NB].l<kl.l)kl=K[0][NB].left();
   if(K[1][NB].l<kh.l)kh=K[1][NB].left();
  }

  P=pmin(kl,kh,ell,hull(hi<=10*TAB?at("1.016"):at("1.006"),at("1.5")),p);
  strict=(i==0 && (n==0||n==NB) && Zmax.l>0);
  if(strict){
   // At zero saving, strict Euler slack is verified from the threshold.
   c=at(".8")+R*b;
   phi=beta*R*c*(p/endpoint(0,0).c+(1-p)/endpoint(1,0).c);
   assert(phi.h<ONE);
   U=1/H;
   Bp=0;
   EG=expected(NB);
   P=pmin(K[0][NB].left(),K[1][NB].left(),ell,hull(hi<=10*TAB?at("1.016"):at("1.006"),at("1.5")),p);

  }else if(lo==0){
   phi=beta*R*c*(p/endpoint(0,0).c+(1-p)/endpoint(1,0).c);
   P=P*I(min(ONE,phi.l),min(ONE,phi.l));
  }
  if(!strict&&hi>0){
   I room=1-amag(EG)*later/beta;
   if((P*frac(hi,TAB)*(1+later)).h>(room*c).l)
      P=(room*c/(frac(hi,TAB)*(1+later))).left();
  }
  assert(P.l>0);
 }
};
const N BAD=INT64_MAX;
N down12(I x){return floorq(Z(x.l)*SCALE,ONE);}
N up12(I x){return ceilq(Z(x.h)*SCALE,ONE);}
struct Result{
 N pivot,zero=BAD,low=-BAD,high=BAD,two=BAD,init=BAD;
};
bool quadratic(I cost,I lin,I sqr,I &out){
 I dc=sq(lin)-4*sqr*cost;
 if(dc.l<=0||lin.l<=0)return false;
 I rt(root(Z(dc.l)*ONE),root(Z(dc.h)*ONE)+1);
 out=2*cost/(lin+rt);
 return true;
}
Result inspect(const Bin& z,const Price& p){
 I M=p.f*z.y-p.e*z.b;
 I P=z.P,t=0;
 if(z.strict){
  t=extra;
  I loss=t*p.v;
  loss={loss.h,loss.h};
  I w=frac(1,24)+at(".7")/Zmax;
  assert((at(".7")*(1-z.phi)).l>=loss.h);
  I lower=P*z.phi.left()+(1-z.phi.left())*w-loss/Zmax;
  I upper=P*z.phi.right()+(1-z.phi.right())*w-loss/Zmax;
  P=I(min(lower.l,upper.l),min(lower.l,upper.l));
 }
 I theta=p.tau*z.c/z.H;
 I sigma=p.h*p.e*(1-theta),a=p.h+sigma*p.v/p.r;
 I det=z.U-a,inv=1/(1+P);
 // Isolate the only occurrence of the nearly cancelling R times P and k.
 I C=p.r*p.h*(R*(P*inv-z.k/beta)-p.e*p.v*theta*P*inv-
                    p.r*sq(det)*inv/(4*p.h*z.U));
 if(C.l<=0)return {C.l};
 I D=sigma*z.c+p.r*(M*(2*a*P-det)+(a+z.U)*t)*inv/2;
 I F=z.U*inv/4;
 I J=p.r*(2*a*P-det)*inv/2,Jstar=p.r*(det+2*z.U*P)*inv/(2*z.U);
 I A=p.r*z.b-ratio_d*z.Bp;
 I B=A-z.c*ratio_d*z.EG/beta;
 I D1=J*A+z.c*(inv*(a+z.U)*p.r*ratio_d*z.EG/(2*beta)-p.h*p.r*z.G/beta);
 if(z.b.l>=I(28).l){
   I scale=z.H/(z.c*at(".7"));
   I x0=scale*(F*sq(M-t)+sq(D)/(4*C));
   I x1=scale*amag(2*F*(M-t)*B+D*D1/(2*C));
   I x2=scale*(F*sq(B)+sq(D1)/(4*C));
   I init=scale*F*sq(M+B-t);
   return {C.l,up12(x0),-up12(x1),up12(x1),up12(x2),up12(init)};
 }
 I x0;
 I Q=F/sq(z.U)+sq(Jstar)/(4*C);
 I L=z.c+p.v*(M-2*F*(M-t)/z.U-D*Jstar/(2*C));
 if(!quadratic(F*sq(M-t)+sq(D)/(4*C),L,sq(p.v)*Q,x0))return {C.l};
 I gam=p.v*x0,Dv=D+Jstar*gam;
 I X=gam*A-2*F*(M-t+gam/z.U)*B-Dv*D1/(2*C);
 I T=M-2*F*(M-t+gam/z.U)/z.U-Dv*Jstar/(2*C);
 I den=z.c+T*p.v;
 if(den.l<=0)return {C.l};
 I za=-X*p.v/den,zb=z.c*I(-later.h,later.h)/den;
 I x2;
 I r0=B+za/z.U,r1=D1+Jstar*za;
 I cost=F*sq(r0)+sq(r1)/(4*C)-za*A;
 I lin=z.c+zb*(A-2*F*r0/z.U-r1*Jstar/(2*C));
 if(!quadratic(cost,lin,sq(zb)*Q,x2))return {C.l};
 I x1=-(X+T*x2*I(-later.h,later.h))/den;
 I ratio=z.H/z.c;
 N init=0;
 if(p.v.l<=radius.h&&p.v.h>=-radius.h){
   I md=M+B-t;
   I z0;
   if(!quadratic(F*sq(md),z.c+p.v*(M+A-2*F*md/z.U),F*sq(p.v)/sq(z.U),z0))return {C.l};
   init=up12(ratio*z0);
 }
 return {C.l,up12(ratio*x0),down12(ratio*x1),up12(ratio*x1),up12(ratio*x2),init};
}
int main(int argc,char**argv){
 if(argc==11){ratio_d=at(argv[10]);argc--;}
 if(argc<8||argc>10){cerr<<"usage: program annual_dir K.txt intervals.txt g costs_out.txt Zmax t [G.txt [delta]]\n";return 2;}
 tab[0].load(string(argv[1])+"/R104044.txt",104044,3);
 tab[1].load(string(argv[1])+"/R104049.txt",104049,1);
 readk(argv[2]);readprice(argv[3]);I g=at(argv[4]);
 ofstream out(argv[5]);assert(out);
 Zmax=at(argv[6]);assert(Zmax.l>0);extra=at(argv[7]);
 if(argc>=9)readg(argv[8]);
 if(argc>=10)radius=at(argv[9]);later=radius*ratio_d;
 N pivot=BAD;int failed=0;
 for(int j=0;j<=NB;j++){
  N fees[5][2]={};
  for(int i=0;i<2;i++){
   Bin z(i,j,g);fees[1][i]=BAD;fees[2][i]=-BAD;
   int q=0;
   for(const Price&p:prices){
    auto t=inspect(z,p);pivot=min(pivot,t.pivot);
    if(t.zero==BAD&&fees[0][i]!=BAD){
      if(failed<10)cerr<<"failed bin "<<j<<" state "<<i<<" price "<<q<<" pivot "<<t.pivot<<"\n";
      ++failed;
    }
    fees[0][i]=max(fees[0][i],t.zero);fees[1][i]=min(fees[1][i],t.low);
    fees[2][i]=max(fees[2][i],t.high);fees[3][i]=max(fees[3][i],t.two);
    fees[4][i]=max(fees[4][i],t.init);++q;
   }
  }
  for(int n=0;n<5;n++)out<<fees[n][0]<<' '<<fees[n][1]<<(n==4?'\n':' ');
 }
 out.close();assert(out);
 cout<<(failed?"FAIL":"PASS")<<" checker A bins="<<(NB+1)*2<<" price_boxes="<<prices.size()<<" min_pivot_floor_1e-15="<<floorq(Z(pivot)*1000000000000000,ONE)<<" failed="<<failed<<"\n";
 return failed!=0;
}
