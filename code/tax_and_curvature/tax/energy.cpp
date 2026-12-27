// Conservative interval operations. No fused operations, nearest binary64.
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Build with assertions and without fast math"
#endif
#include <cfenv>
#include <limits>
#include <algorithm>
#include <cstdio>
#include <cassert>
#include <cmath>
#include <fstream>
#include <vector>
using namespace std;
struct I{
 double l,u;
 I(double x=0):l(x-1e-14*(1+abs(x))),u(x+1e-14*(1+abs(x))){}
 I(double x,double y):l(x-1e-14*(1+abs(x))),u(y+1e-14*(1+abs(y))){assert(l<=u);}
};
I operator+(I x,I y){return {x.l+y.l,x.u+y.u};}
I operator-(I x,I y){return {x.l-y.u,x.u-y.l};}
I operator*(I x,I y){double a=x.l*y.l,b=x.l*y.u,c=x.u*y.l,d=x.u*y.u;return {min({a,b,c,d}),max({a,b,c,d})};}
I operator/(I x,I y){assert(y.l>0||y.u<0);return x*I(1/y.u,1/y.l);}
I pw(I x,int n){I y=1;while(n){if(n&1)y=y*x;n/=2;x=x*x;}return y;}
I sq(I x){return {x.l*x.u<=0?0:min(x.l*x.l,x.u*x.u),max(x.l*x.l,x.u*x.u)};}
I wage(double x){
 double t=pow(x,.36);I rhs=pw(x,9);
 assert(pw(t-1e-11,25).u<rhs.l&&pw(t+1e-11,25).l>rhs.u);
 return {t-1e-11,t+1e-11};
}
struct Price{I R,r,w,e,f,v,x;};
I delta=I(341)/3000,S=.50625/delta;
Price price(double x,double z){
 I w=wage(x),a=wage(z);
 I R=.928+delta*w/x,r=.928+delta*a/z;
 if(abs(x-z)<1e-5){
  I y(min(x,z),max(x,z)),u(min(w.l,a.l),max(w.u,a.u));
  return {R,r,w,.64*delta*u/sq(y),.36*u/y,I(z)-x};
 }
 return {R,r,w,delta*(w/x-a/z)/(I(z)-x),(a-w)/(I(z)-x),I(z)-x};
}
Price prices(double x,double X,double z,double Z){
 Price a=price(x,z),b=price(X,Z);
 return {{b.R.l,a.R.u},{b.r.l,a.r.u},{a.w.l,b.w.u},{b.e.l,a.e.u},{b.f.l,a.f.u},{z-X,Z-x},{x,X}};
}
vector<double> grid,tab[4];
I interp(I x,int j){
 assert(x.u<=120.00001);
 auto run=[&](double y){
  y=max(0.,y); int b=upper_bound(grid.begin(),grid.end(),y)-grid.begin()-1;
  if(b>=int(grid.size())-1)return I(tab[j].back());
  return I(tab[j][b])+(I(y)-grid[b])*(I(tab[j][b+1])-tab[j][b])/(I(grid[b+1])-grid[b]);
 };
 return {run(x.l).l,run(x.u).u};
}
I h=.994,m=.0444,tau,k=.0192,j=.0115;
I Rmin=1.041667,Rplus=1.029147;
I income(Price p,int i){return p.w*(.85625+.4*i)-.008*S*p.x;}
I clip(I x){return {max(0.,min(120.,x.l)),max(0.,min(120.,x.u))};}
I envelope(Price p,double t,double u,int i){
 I ell=.8+.4*i,Y=income(p,i),ya=.820619+.4*i,yb=i?1.298715:.871580,av=1.0851475;
 I cap=(1-u)/(m*u);
 I cash=p.R*cap+Y;
 I lo=(cash-ya)/Rmin;
 I v=clip(lo);
 I intercept=interp(v,i)-.04*Rmin*v+.04*(Y-ya);
 I pv=.04*(Y+av/(Rplus-1)+(yb-av)*.8/(Rplus-.8));
 I top=pv;
 if(t>.0001){
  I b=(1-t)/(m*t);
  I c=p.R*b+Y;
  I a=(c-yb)/Rplus;
  if(a.u<120)top=interp(clip(a),2+i)-.04*p.R*b;
 }
 I tt(t,u),pr=.04*p.R/m;
 I low=pr+tt*(intercept-pr);
 I high=pr+tt*(top-pr);
 I cash1=p.R/m+tt*(Y-p.R/m);
 return {low.l,min(high.u,cash1.u)};
}
long long n=0;

bool test(Price p,int i,I t,I c,I fee,I slope){
 I d=(1-t)/m,ell=.8+.4*i;
 I M=(p.f*(ell+.05625)-.008*S)*t-p.e*d;
 I Dlt=m*((p.R-1)*d+income(p,i)*t-c);
 I U=1+Dlt,V=1-tau*c;
 I he=h*p.e;
 I T=he*tau*S*(fee*t+slope*d);
 I K=k*(t+j*d),deltaK=k*j/m*Dlt,N=K+deltaK;
 I A=U+N,B=p.r*(h-1-Dlt-2*N)+he*p.v*V,C=p.r*(deltaK*p.r+K*((1-h*.96)*p.r-h*.96*p.e*p.v));
 I D=(0-U-2*N)*M+T*c*p.v,E=2*N*p.r*M+he*c*V,F=N*sq(M)+T*sq(c);
 if(A.l<=0)return false;
 I J=C-sq(B)/(4*A),G=E-B*D/(2*A),L=F-sq(D)/(4*A);
 if(J.l<=0||L.l<=0)return false;
 if((4*J*L-sq(G)).l>0)return true;
 return p.v.l>0&&G.l>0&&(G*p.v-2*J*d).l>=0&&(L*sq(p.v)-G*d*p.v+J*sq(d)).l>0;
}
struct Box{
 int i; double x,X,z,Z,t,u,a,b;
};
I charge,slope;
bool rec(Box q,int depth=0){
 n++;
 auto [i,x,X,z,Z,t,u,a,b]=q;
 Price p=prices(x,X,z,Z);
 I w=envelope(p,t,u,i);
 a=max(a,w.l); b=min(b,w.u);
 if(b<a||test(p,i,I(t,u),I(a,b),charge,slope))return true;
 if(depth>54){
  printf("FAIL i%d x %.9f z %.9f t %.9f c %.9f n %lld\n",i,x,z,t,a,n);
  return false;
 }
 Box l={i,x,X,z,Z,t,u,a,b},r=l;
 double e=max({(X-x)*.4,(Z-z)*.6,(u-t)*4,b-a});
 if(e==b-a)r.a=l.b=(a+b)/2;
 else if(e==(X-x)*.4)r.x=l.X=(x+X)/2;
 else if(e==(Z-z)*.6)r.z=l.Z=(z+Z)/2;
 else r.t=l.u=(t+u)/2;
 return rec(l,depth+1)&&rec(r,depth+1);
}
int main(int argc,char** argv){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST && argc==3);
 int count=19;
 ifstream fs(argv[1]);long long x;
 while(fs>>x){
   grid.push_back(x/1e10);
   for(auto &v:tab){fs>>x;v.push_back(x/1e10);}
 }
 assert(grid.size()==3651);
 ifstream fl(argv[2]);
 long long X,z,Z,t,B;
 int rows=0,errors=0;
 long long a,b;
 while(fl>>x>>X>>z>>Z>>t>>B>>a>>b){
  rows++;
  tau=t/1e6;slope=B/1e6;
  for(int i=0;i<2;i++){
   charge=(i?b:a)/1e6;
   if(!rec({i,x/1e6-1e-13,X/1e6+1e-13,z/1e6-1e-13,Z/1e6+1e-13,0,1,0,2})){
    printf("row %d\n",rows);errors++;fflush(stdout);
   }
  }
 }
 assert(rows==count && errors==0);
 printf("PASS moving-path log comparison, %d price rectangles, %lld boxes visited.\n",rows,n);
}
