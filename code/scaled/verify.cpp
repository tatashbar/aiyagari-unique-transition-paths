// Integer interval checker. Compile with g++ -O3 -std=c++17 -ftrapv.
// Scale 2^44. GCC signed right shift implements floor division.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <map>
#include <string>
using namespace std;
using T=int64_t;
using W=__int128;
constexpr int n=44;
constexpr T Q=T(1)<<n;
T fit(W x) { if(x<=INT64_MIN||x>INT64_MAX) abort(); return T(x); }
T down(W x,T y) {if(y<=0) abort(); return fit(x/y-(x%y<0)); }
T up(W x,T y) {return -down(-x,y);}
struct I {
 T a,b;
 I(): a(0),b(0){}
 I(T x): a(x),b(x){}
 I(T x,T y): a(x),b(y){ if(x>y)abort(); }
};
I frac(T a,T b){return {down(W(a)*Q,b),up(W(a)*Q,b)};}
I operator+(I x,I y){return {fit(W(x.a)+y.a),fit(W(x.b)+y.b)};}
I operator-(I x){return {-x.b,-x.a};}
I operator-(I x,I y){return x+-y;}
I operator*(I x,I y){
 W a=W(x.a)*y.a,b=W(x.b)*y.b,c=W(x.a)*y.b,d=W(x.b)*y.a;
 return {fit(min(min(a,b),min(c,d))>>n),fit(-((-max(max(a,b),max(c,d)))>>n))};
}
I twice(I x){return x+x;}
I sq(I x){auto a=x*x;return {max(T(0),a.a),a.b};}
I inv(I x){return {down(W(Q)*Q,x.b),up(W(Q)*Q,x.a)};}
I operator/(I x,I y){return x*inv(y);}
I powi(I x,int k){I v(Q);while(k>0){if(k&1)v=v*x;k>>=1;if(k)x=sq(x);}return v;}
T read_decimal(string s){
 bool neg=s[0]=='-'; if(neg)s=s.substr(1);
 auto pos=s.find('.');if(pos==string::npos)s+='.',pos=s.size()-1;
 if(s.size()>pos+9)abort();
 s.erase(pos,1);s.append(pos+8-s.size(),'0');
 for(char c:s)if(c<'0'||c>'9')abort();
 return (neg?-1:1)*stoll(s);
}
constexpr T P=100000000;
I ix(T x,T y){return {down(W(x)*Q,P),up(W(y)*Q,P)};}
I ix(T x){return ix(x,x);}
I watt(T x){
 static map<T,I> cache;
 auto it=cache.find(x);if(it!=cache.end())return it->second;
 if(x<P/2||x>P*3/2)abort();
 I rhs=powi(ix(x),9);
 T lo=Q/2,hi=Q*3/2;
 while(hi-lo>1){
   T m=(lo+hi)/2;
   if(powi(I(m),25).b<=rhs.a)lo=m;else hi=m;
 }
 T z=lo+1;while(powi(I(z),25).a<rhs.b)++z;
 return cache[x]=I(lo,z);
}
const I one(Q),disc=frac(24,25),d=frac(23,25),alpha=frac(9,25),eta=frac(16,25);
const I a0=ix(12044000,12049000),S=frac(9,16)/a0;
I gr(T x){return d+a0*watt(x)/ix(x);}
struct Sec {I e,f;};
Sec slopes(T x,T y){
 if(y<x)swap(x,y);
 static map<pair<T,T>,Sec> cache;
 auto key=make_pair(x,y);
 auto it=cache.find(key);if(it!=cache.end())return it->second;
 auto w=watt(x),z=watt(y);
 Sec s;
 if(x==y) s={eta*w/sq(ix(x)),alpha*w/ix(x)};
 else s={(w/ix(x)-z/ix(y))/ix(y-x),(z-w)/ix(y-x)};
 return cache[key]=s;
}
struct Prices {I r,v,e,f;};
Prices prices(T x,T X,T y,T Y){
 auto a=slopes(X,Y),b=slopes(x,y);
 return {{gr(Y).a,gr(y).b},ix(y-X,Y-x),a0*I(a.e.a,b.e.b),I(a.f.a,b.f.b)};
}
I h,g,k,l;
const I mult(25*Q);
I H0,H1,L0,L1;
struct Claim {
 I ell, tau, slope, intercept;
 long long tries=0;
 // w=1/(1+b/25); D=c-.04Rb; Y=y/(vec*c); Xhat=X/(vec*c), vec=e*v.
 bool prove(T x,T X,T y,T Y,I w,I dt,int depth=0){
   if(++tries>2000000||depth>36)return false;
   Prices p=prices(x,X,y,Y);
   I R={gr(X).a,gr(x).b},r=p.r,v=p.v*p.e;
   I income=ell*I(watt(x).a,watt(X).b);
   I H=H0+H1*w, L=(L0+L1*w)/H;
   I change=((disc*R-one)*mult*(one-w)+(income-dt)*w)/H;
   I dU=g*change,U=one+dU, dL=l*change,Lp=L+dL;
   I c=R+(dt-R)*w;
   I m=(p.f/p.e*ell*w-mult*(one-w))/c;
   I V=one-tau*(c/H);
   I A=U+Lp;
   if(A.a<=0)return false;
   I B=v*V-r*(dU+twice(Lp));
   I C=r*(L*(r-disc*R)+dL*r);
   I ia=inv(twice(twice(A)));
   I G=C-sq(B)*ia;
   if(G.a>0){
     // Proposed charge W=intercept+slope*b, p normalized by H*(e*v*c)^2.
     // (W/H) is fractional linear in w. Use a minorant: 1+v*Y>0.
     auto ratio=[&](I t){return (slope*mult+(intercept-slope*mult)*t)/(H0+H1*t);};
     I K=(I(min(ratio(w.a).a,ratio(w.b).a))*tau*S/p.e).a;
     I D=-(U+twice(Lp))*m;
     // After minimizing over Y the remaining polynomial in Xhat is G Xhat^2+J Xhat+F.
     I J=V+(r*(twice(Lp)-U*dU)+v*V*(U+twice(Lp)))*m*twice(ia)-twice(B*v*K*ia);
     I F=K-sq(U*m)*ia-v*K*(twice(D)+v*K)*ia;
     I det=twice(twice(G*F))-sq(J);
     if(det.a>0)return true;
     // Rival a>=0 implies v Xhat>=-b/c. Minimize on this half-line.
     if(v.a>0||v.b<0){
       I bc=mult*(one-w)/c;
       I s=J*v-twice(G*bc);
       if(s.a>0&&(G*sq(bc)-J*bc*v+F*sq(v)).a>0)return true;
     }
   }
   // Binary bisection. Scores are used solely to choose which variable to bisect.
   T u=ix(X-x).b, z=ix(Y-y).b;
   T q=w.b-w.a;
   T o=(I(dt.b-dt.a)*I(w.b)).b;
   T best=max({u,z,q,o});
   if(best==0)return false;
   if(best==q){
     T t=(w.a+w.b)/2;
     return prove(x,X,y,Y,{w.a,t},dt,depth+1)&&prove(x,X,y,Y,{t,w.b},dt,depth+1);
   }
   if(best==o){
     T t=(dt.a+dt.b)/2;
     return prove(x,X,y,Y,w,{t,dt.b},depth+1)&&prove(x,X,y,Y,w,{dt.a,t},depth+1);
   }
   if(best==u){
     T t=(x+X)/2;
     return prove(x,t,y,Y,w,dt,depth+1)&&prove(t,X,y,Y,w,dt,depth+1);
   }
   T t=(y+Y)/2;
   return prove(x,X,t,Y,w,dt,depth+1)&&prove(x,X,y,t,w,dt,depth+1);
 }
};
// The aggregation step uses the original decimal coefficients, scaled by P.
struct Group {
 T tau=0, slope=0, cost[2]={0,0};
 bool seen[2]={false,false};
 void add(int i,T a,T m,T c){
   if(a<=0||a>10*P||m<0||m>10*P||c<0||c>10*P)abort();
   if(tau&&(a!=tau||m!=slope))abort();
   if(seen[i]&&c!=cost[i])abort();
   tau=a; slope=m; cost[i]=c; seen[i]=true;
 }
};
struct Minimum {
 string label;
 T norm=INT64_MAX,raw=INT64_MAX;
 void include(T x,T X,T y,T Y,const Group& z){
   if(label!="overall"){
     T f=read_decimal(label.substr(0,label.find('/')));
     T top=read_decimal(label.substr(label.find('/')+1));
     if(100*max(x,y)>max<T>(12210000000LL,92*top+976140000LL))return;
     if(10*min(X,Y)<min(T(984000000),T(9*f+98400000)))return;
   }
   if(!z.seen[0]||!z.seen[1])abort();
   // N/(100 P^2) = 1 - 4.68 m X - (c0+c1)/2, in unscaled units.
   W N=100*W(P)*P-468*W(z.slope)*X-50*W(P)*(z.cost[0]+z.cost[1]);
   norm=min(norm,down(N,100*P));
   // 0.5625*0.40 = 9/40. Divide only once for each output.
   W top=N*9*z.tau, bot=4000*W(P)*P;
   raw=min(raw,fit(top/bot-(top%bot<0)));
 }
};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 auto get=[](){string s;if(!(cin>>s))abort();return read_decimal(s);};
 h=ix(get());g=ix(get());k=ix(get());l=ix(get());
 H0=mult*g;H1=h-H0;L0=mult*l;L1=k-L0;
 int i;
 long long total=0,nrows=0,nfail=0;
 map<array<T,4>,Group> groups;
 while(cin>>i){
   T x=get(),X=get(),y=get(),Y=get(),b=get(),B=get(),t=get(),T1=get();
   if(i<0||i>1||x>X||y>Y||b<0||(B!=-P&&b>B)||t<=0||t>T1)abort();
   T a=get(),m=get(),c=get();
   groups[{x,X,y,Y}].add(i,a,m,c);
   I w(B<0?0:frac(25*P,25*P+B).a,frac(25*P,25*P+b).b);
   Claim row{frac(4+2*i,5),ix(a),ix(m),ix(c)};
   bool ok=row.prove(x,X,y,Y,w,ix(t,T1));
   total+=row.tries;
   ++nrows;
   if(!ok)++nfail;
 }
 if(!cin.eof()||nrows==0)abort();
 cout<<(nfail?"FAIL":"PASS")<<" energy A, "<<nrows<<" claims, "<<groups.size()
     <<" groups, "<<total<<" boxes, "<<nfail<<" failures\n";
 if(nfail)return 1;
 cout<<"s_range normalized_1e-8 raw_1e-8\n";
 bool valid=true;
 for(string tag:{"overall",".838/.86",".86/.90",".90/.95",".95/1.18","1.18/1.23","1.23/1.25","1.25/1.27","1.27/1.28","1.28/1.29","1.29/1.297",".86/1.18",".9846/1.0158"}){
   Minimum z{tag};
   for(auto& [pair,group]:groups)z.include(pair[0],pair[1],pair[2],pair[3],group);
   if(z.norm==INT64_MAX)abort();
   cout<<tag<<" "<<z.norm<<" "<<z.raw<<"\n";
   valid=valid&&z.norm>0&&z.raw>0;
 }
 cout<<(valid?"PASS":"FAIL")<<" margins A\n";
 return !valid;
}
