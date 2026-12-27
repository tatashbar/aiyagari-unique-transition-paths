#include <cassert>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <vector>
#include <limits>
using namespace std;
// Binary64 with conservative guard per operation
double guard(double x){assert(std::isfinite(x) && std::abs(x)<1.e100);return std::abs(x)*1e-13+1e-17;}
double dn(double x){return x-guard(x);}
double up(double x){return x+guard(x);}
struct I{
 double l,h;
 I():l(0),h(0){}
 I(double x):l(dn(x)),h(up(x)){}
 I(double a,double b):l(a),h(b){assert(l<=h);}
};
I read(){long long a,b;std::cin>>a>>b;assert(std::cin);return I(dn(double(a)/1e14),up(double(b)/1e14));}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return {dn(a.l*b.l),up(a.h*b.h)};
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return {dn(std::min({x,y,z,w})),up(std::max({x,y,z,w}))};
}
I operator/(I a,I b){assert(b.l>0);return a*I(dn(1/b.h),up(1/b.l));}
I sq(I x){return x*x;}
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
struct Asset{I b,c,H,U,V;Trip L,H1;};
struct Price{I v,f,e,r,gain;Trip T;};
struct Dcell{bool hi;I d,sc,sm,eta,del;};
I mean3(Trip m,const Dcell& y){
 if(y.hi)std::swap(m.a,m.c);
 I u=y.d;
 auto point=[&](I x){return (m.a+m.b*x+m.c*sq(x))/(I(1)+x+sq(x));};
 I v=point(I(u.l)),w=point(I(u.h));
 I mid=(m.a+m.b*(I(u.l)+u.h)/2+m.c*I(u.l)*u.h)/(I(1)+(I(u.l)+u.h)/2+I(u.l)*u.h);
 return {std::min({v.l,w.l,mid.l}),std::max({v.h,w.h,mid.h})};
}
int main(int argc,char**argv){
 static_assert(std::numeric_limits<double>::is_iec559);
 int n,m;std::cin>>n>>m;int steps=std::stoi(argv[1]);assert(steps>0&&steps<=5000);
 auto trip=[](){return Trip{read(),read(),read()};};
 std::vector<Price> vs;
 for(int j=0;j<m;j++)vs.push_back({read(),read(),read(),read(),read(),trip()});
 std::vector<Asset> bs;
 for(int j=0;j<2*n;j++)bs.push_back({read(),read(),read(),read(),read(),trip(),trip()});
 std::vector<Dcell> ds;
 for(bool hi:{false,true})for(int l=0;l<steps;l++){
  I d(std::max(0.,dn(double(l)/steps)),up(double(l+1)/steps));
  Dcell u{hi,d,hi?d:I(1),hi?I(1):d,I(0),I(std::max(0.,dn(1-d.h)),up(1-d.l))};
  u.eta=mean3({I(1)/3,I(2)/3,I(1)},u);ds.push_back(u);
 }
 std::vector<std::vector<long long>> out(m,std::vector<long long>(2*n));
 for(int i=0;i<2*n;i++){
  auto [b,c,H,U,V,L,H1]=bs[i];
  I ell=i<n?.8:1.2;
  for(auto y:ds){
   I s=y.sc,d=y.d;
   if((c*y.sm-.783*s).h<0)continue;
   I P=std::min(mean3(L,y).l,mean3(H1,y).l);
   I k=.0064, K=k*U*P;
   I A=U+K;
   I w=H*(I(1)+d+sq(d))/sq(sq(c));
   for(int j=0;j<m;j++){
    auto [v,f,e,r,gain,T]=vs[j];
    int sign=v.h>1e-10?1:-1;
    I t=sign==1?v:-v;
    I h=(v.h<.065?.999:1.0024);
    I M=f*ell-e*b;
    I B=r*(h-U-2*K)+h*e*V*v*y.eta;
    I C=K*sq(r)-k*h*mean3(T,y);
    I D=-(U+2*K)*M*s;
    I E=(2*K*r*M+h*e*c*V/3)*s;
    I F=K*sq(M)*sq(s);
    double lo=std::max(0.,(c*y.del/I(t.h)).l),hi=t.l>0?(c*y.del/I(t.l)).h:INF;
    I cap1=(c*y.sm-(i<n?.783:.953)*s)/(i<n?.044:.0311)-b*s;
    I cap2=(c*y.sm-(i<n?.969:1.012)*s)/.025-b*s;
    I cap=I(std::max(cap1.h,cap2.h));
    int yz=sign*(y.hi?1:-1);
    double loss=0;
    for(int xx:{-1,1}){
     I end=xx==1?cap:b*s;
     if(end.h<0)continue;
     double mx=t.l>0?(end/I(t.l)).h:INF;
     int xq=xx*sign;
     double val=box(A.l,(B*(yz*xq)).l,C.l,(D*yz).l,(E*xq).l,F.l,lo,hi,mx);
     loss=std::max(loss,-val);
    }
    if(loss>0){
     assert(d.l>0);
     double z=(I(loss)*w/(h*gain*.843*(y.hi?d:d*sq(d)))).h;
     assert(z<1e7);auto amount=(long long)std::ceil(up(z*1.e7));
     out[j][i]=std::max(out[j][i],amount);
    }
   }
  }
 }
 for(auto&row:out){for(auto a:row){std::cout<<a<<" ";}std::cout<<"\n";}
}
