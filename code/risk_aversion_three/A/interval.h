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
I pwrt(I x){
 assert(x.l>0);
 double a=sqrt(x.l)-1e-11,b=sqrt(x.u)+1e-11;
 assert(a>0 && sq(a).u<=x.l&&sq(b).l>=x.u);
 return {a,b};
}
double decay93(int n){double t=1;while(n-->0)t*=.93;return t;}
static_assert(numeric_limits<double>::is_iec559);
