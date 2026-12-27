// Exact dyadic box arithmetic and Schur complement certificate.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <algorithm>
#include <string>
#include <array>
using namespace std;
using Wide = __int128;
using N = int64_t;
constexpr int bits = 43;
constexpr N Q = N(1) << bits;
inline void require(bool ok){ if(!ok){cerr<<"FAIL B: invalid input or arithmetic\n";exit(1);} }
inline N narrow(Wide a){ require(a>=-Wide(1LL<<61) && a<=Wide(1LL<<61)); return (N)a; }
inline N down(Wide a){return narrow(a>>bits);}
inline N up(Wide a){return -down(-a);}
inline N flo(Wide n, Wide d){require(d>0);return narrow(n<0 ? -((-n+d-1)/d) : n/d);}
struct I {
 N lo,hi;
 I(N v=0):lo(narrow(Wide(Q)*v)),hi(lo){}
 I(N a,N b):lo(a),hi(b){require(a<=b);}
 static I frac(Wide n,Wide d){return {flo(n*Q,d),-flo(-n*Q,d)};}
 I operator-()const{return {-hi,-lo};}
 I operator+(I y)const{return {narrow(lo+Wide(y.lo)),narrow(hi+Wide(y.hi))};}
 I operator-(I y)const{return {narrow(lo-Wide(y.hi)),narrow(hi-Wide(y.lo))};}
 I operator*(I y)const{
  Wide a=Wide(lo)*y.lo,b=Wide(lo)*y.hi,c=Wide(hi)*y.lo,d=Wide(hi)*y.hi;
  return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
 }
 I operator/(I y)const{
  require(y.lo>0);return {flo(Wide(lo)*Q,lo<0?y.lo:y.hi), -flo(-Wide(hi)*Q,hi>0?y.lo:y.hi)};
 }
 I sq()const{
  N a=max(-lo,hi),b=max(N(0),max(lo,-hi));return {down(Wide(b)*b),up(Wide(a)*a)};
 }
 I left()const{return {lo,lo};}
 I right()const{return {hi,hi};}
};
I span(I a,I b){return {a.lo,b.hi};}
constexpr N unit=100000000;
I decimal(string s, N *scaled=nullptr){
 require(s.size()>0 && s.size()<=20);
 Wide n=0,d=1;
 bool after=false,negative=s[0]=='-',digit=false;
 for(size_t i=negative;i<s.size();i++){
  if(s[i]=='.'&&!after){after=true;continue;}
  require('0'<=s[i]&&s[i]<='9');
  digit=true;
  n=n*10+s[i]-'0'; if(after)d*=10;
 }
 require(digit);
 if(negative)n=-n;
 if(scaled){
  require(unit%d==0 && -2*d<=n && n<=2*d);
  *scaled=N(n*(unit/d));
 }
 return I::frac(n,d);
}
I operator""_i(const char*s){return decimal(s);}
const I alpha=.36_i,eta=.64_i,beta=.96_i,depr=.92_i,mp=span(.12044_i,.12049_i);
const I stationary=.5625_i/mp;
I power25(I y){I t=y.sq().sq().sq();return t.sq()*t*y;}
I wage(N x){
 static map<N,I> cache;
 if(auto it=cache.find(x);it!=cache.end())return it->second;
 I m{x,x};I p=m.sq().sq().sq()*m;
 N l=Q/2,h=Q+Q/3;
 require(power25({l,l}).hi<=p.lo && p.hi<=power25({h,h}).lo);
 while(h-l>1){
  N y=(h+l)/2;
  I q=power25({y,y});
  if(q.lo>=p.hi)h=y;
  else if(q.hi<=p.lo)l=y;
  else{
   N delta=1;
   while(power25({y-delta,y-delta}).hi>p.lo || power25({y+delta,y+delta}).lo<p.hi){
    require(delta<(Q>>12));delta*=2;
   }
   l=y-delta;h=y+delta;break;
  }
 }
 return cache[x]={l,h};
}
struct Sec{I f,e;};
Sec slopes(N a,N b){
 if(a>b)swap(a,b);
 I x{a,a},p{b,b},w=wage(a),u=wage(b);
 I f=span(alpha*u/p,alpha*w/x), e=span(eta*u/p/p,eta*w/x/x);
 if(b-a>10000){
   I fs=(u-w)/(p-x),es=(w/x-u/p)/(p-x);
   f=I(max(f.lo,fs.lo),min(f.hi,fs.hi)); e=I(max(e.lo,es.lo),min(e.hi,es.hi));
 }
 return {f,e*mp};
}
struct Cell{
 I x,p,v,w,r,R,f,e;
 Cell(I a,I b):x(a),p(b),v(b-a){
  w=span(wage(x.lo),wage(x.hi));
  r=depr+mp*span(wage(p.hi)/p.right(),wage(p.lo)/p.left());
  R=depr+mp*span(wage(x.hi)/x.right(),wage(x.lo)/x.left());
  Sec low=slopes(x.hi,p.hi),high=slopes(x.lo,p.lo);
  f=span(low.f,high.f);e=span(low.e,high.e);
 }
};
struct Weight{ I h,g,k,l,tau; };
// Normalize b, c, H, L, M, z, q by 1+.04*b, then divide the polynomial by its cube.
// y is the interval for c-.04*R*b. allowance is the proposed normalized
// redistribution cost after division by tau*e*S.
bool prove(const Cell& P, Weight T, I t, I y, I ell, I allowance){
 I s=I(1)-t,b=I(25)*s;
 I d=(beta*P.R-I(1))*b+t*(P.w*ell-y); // normalized b'-b
 I c=P.R+t*(y-P.R);
 I H=I(25)*T.g+t*(T.h-I(25)*T.g),L=I(25)*T.l+t*(T.k-I(25)*T.l);
 I dH=T.g*d,dL=T.l*d;
 I V=t*(T.h-T.tau*y)+s*(I(25)*T.g-T.tau*P.R);
 I J=H+dH,K=L+dL;
 I M=t*P.f*ell-P.e*b;
 I A=J+K,B=P.e*P.v*V-P.r*(dH+I(2)*K);
 I C=P.r*(L*(P.r-beta*P.R)+P.r*dL);
 I D=-(J+I(2)*K)*M;
 I E=I(2)*K*P.r*M+P.e*c*V;
 I F=K*M.sq();
 I c0=I(4)*A*C-B.sq();
 if(A.lo<=0||c0.lo<=0)return false;
 I fee=(P.e*T.tau*stationary*allowance).left();
 auto test=[&](I charge){
   I aug=charge*c;
   I d1=D+aug*P.v,f1=F+aug*c;
   I f0=I(4)*A*f1-d1.sq(),e0=I(2)*A*E-B*d1;
   if((c0*f0-e0.sq()).lo>0)return true;
   // Restrict q using a>=0. For v<0 use -q in place of q.
   if(f0.lo<=0 || (P.v.lo<=0 && P.v.hi>=0))return false;
   I v=P.v;
   if(v.hi<0){v=-v;e0=-e0;}
   if(e0.hi<=0)return false;
   if(e0.lo<0 && (c0*f0-e0.left().sq()).lo<=0)return false;
   if((c0*b).hi>=(e0.right()*v).lo)return false;
   I tmax=(b/v).right();
   if((c0*tmax).hi>e0.hi)return false;
   return (f0+tmax*(c0*tmax-I(2)*e0)).lo>0;
 };
 return test(fee) || (fee.lo>Q/2 && test(fee*.75_i));
}
struct Row{
 Weight T;
 I x,p,t,y,ell,slope,intercept;
};
N boxes=0;
double display(N a){return double(a)/Q;}
ostream& operator<<(ostream& os,I a){return os<<'['<<display(a.lo)<<','<<display(a.hi)<<']';}
N width(I x){return x.hi-x.lo;}
bool subdivide(const Row& row, const Cell& P, I t,I y,int depth){
 boxes++;
 I k=I(25)*row.slope;
 I allowance=k+t*(row.intercept-k);
 if(prove(P,row.T,t,y,row.ell,allowance))return true;
 N wt=width(t)*4,wy=up(Wide(width(y))*5*t.hi),wx=width(P.x)*3,wp=width(P.p);
 N w=max({wt,wy,wx,wp});
 if(depth>=48 || w<100){
  cerr<<"FAIL B: x="<<P.x<<" p="<<P.p<<" normalized t="<<t<<" residual="<<y<<" allowance="<<allowance<<'\n';
  return false;
 }
 auto one=[](I a){return I(a.lo,(a.lo+a.hi)/2);};
 auto two=[](I a){return I((a.lo+a.hi)/2,a.hi);};
 if(w==wt)return subdivide(row,P,one(t),y,depth+1)&&subdivide(row,P,two(t),y,depth+1);
 if(w==wy)return subdivide(row,P,t,one(y),depth+1)&&subdivide(row,P,t,two(y),depth+1);
 if(w==wx)return subdivide(row,Cell(one(P.x),P.p),t,y,depth+1)&&subdivide(row,Cell(two(P.x),P.p),t,y,depth+1);
 return subdivide(row,Cell(P.x,one(P.p)),t,y,depth+1)&&subdivide(row,Cell(P.x,two(P.p)),t,y,depth+1);
}
I get(istream& in,N* value=nullptr){string s;require(bool(in>>s));return decimal(s,value);}
// Keep the original decimal inputs exact in units of 10^-8 for the
// aggregate bounds. Each price rectangle must use the same multiplier
// and slope for the two states, with one intercept per state.
struct Pair {
 N tau=0, slope=0, c[2]={};
 bool seen[2]={};
 void add(int i,N t,N m,N a){
  require(t>0 && m>=0);
  if(tau!=0)require(t==tau && m==slope);
  if(seen[i])require(a==c[i]);
  tau=t;slope=m;c[i]=a;seen[i]=true;
 }
};
using Groups=map<array<N,4>,Pair>;
void report(const Groups& groups){
 for(string label:{"overall",".838/.86",".86/.90",".90/.95",".95/1.18","1.18/1.23","1.23/1.25","1.25/1.27","1.27/1.28","1.28/1.29","1.29/1.297",".86/1.18",".9846/1.0158"}){
  N bound=0, high=2*unit;
  if(label!="overall"){
   N f,end;
   decimal(label.substr(0,label.find('/')),&f);
   decimal(label.substr(label.find('/')+1),&end);
   high=max<N>(122100000,(92*end+99)/100+9761400);
   require((9*f)%10==0);
   bound=min<N>(98400000,9*f/10+9840000);
  }
  N normalized=INT64_MAX,raw=INT64_MAX;
  for(auto& [key,g]:groups){
   require(g.seen[0]&&g.seen[1]);
   N xhi=key[1],phi=key[3];
   if(xhi<bound||phi<bound||key[0]>high||key[2]>high)continue;
   // mu = 1 - 4.68*m*x_hi - (c[0]+c[1])/2.
   // The lower raw coefficient uses .5625*.40 = 9/40.
   constexpr Wide den=Wide(100)*unit*unit;
   Wide num=den-Wide(468)*g.slope*xhi-Wide(50)*(g.c[0]+g.c[1])*unit;
   require(num>0);
   normalized=min(normalized,flo(num*unit,den));
   raw=min(raw,flo(num*9*g.tau,den*40));
  }
  require(normalized<INT64_MAX && normalized>0 && raw>0);
  cout<<"B "<<label<<' '<<normalized<<' '<<raw<<'\n';
 }
}
int main(int argc,char**argv){
 require(argc==2);
 ifstream in(argv[1]);
 Weight T{get(in),get(in),get(in),get(in),I(1)};
 require(T.k.lo>=0&&T.l.lo>=0&&(T.h-I(24)*T.k).lo>=0&&(T.g-I(24)*T.l).lo>=0);
 int n=0;
 Groups groups;
 while((in>>ws).peek()!=EOF){
  I state=get(in);
  require(state.lo==state.hi&&(state.lo==0||state.lo==Q));
  array<N,4> key;
  N mult,m,a;
  I x0=get(in,&key[0]),x1=get(in,&key[1]),p0=get(in,&key[2]),p1=get(in,&key[3]);
  I b0=get(in),b1=get(in),d0=get(in),d1=get(in);
  T.tau=get(in,&mult);
  I slope=get(in,&m),intercept=get(in,&a);
  groups[key].add(state.lo==0?0:1,mult,m,a);
  require(T.tau.lo>0&&x0.lo>0&&p0.lo>0&&b0.lo>=0&&d0.lo>0);
  I t=span(b1.lo==-Q?I(0):I(25)/(I(25)+b1),I(25)/(I(25)+b0));
  Row row{T,span(x0,x1),span(p0,p1),t,span(d0,d1),state.lo==0?.8_i:1.2_i,slope,intercept};
  ++n;
  if(!subdivide(row,Cell(row.x,row.p),row.t,row.y,0)){
   cerr<<"FAIL B: row "<<n<<"\n";
   return 1;
  }
 }
 require(in.eof()&&n>0);
 report(groups);
 cout<<"PASS B: "<<n<<" cost inequalities using "<<boxes<<" boxes\n";
}
