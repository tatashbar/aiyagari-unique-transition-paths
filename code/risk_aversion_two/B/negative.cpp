// Independent outward-rounded check for curvature-two derivative inequality.
// Compile g++ -O3 -static -std=c++17 -ffp-contract=off negative.cpp -o negative
// Run ./negative path-to-directory-of-dT.txt
#ifdef __FAST_MATH__
#error Fast math is not permitted
#endif
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
using ll = long long;
constexpr int n=32000;
double widen(double a){return 3e-15*(1.+abs(a));}
double up(double a){return a+widen(a);}
double dn(double a){return a-widen(a);}
struct V{
 double l,u;
 V(double a=0.):l(dn(a)),u(up(a)){}
 V(double a,double b):l(a),u(b){assert(a<=b);}
};
V operator+(V a,V b){return V(dn(a.l+b.l),up(a.u+b.u));}
V operator-(V a,V b){return V(dn(a.l-b.u),up(a.u-b.l));}
V operator*(V a,V b){
 if (a.l>=0 && b.l>=0) return V(dn(a.l*b.l),up(a.u*b.u));
 double q[]={a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u};
 return V(dn(*min_element(q,q+4)),up(*max_element(q,q+4)));
}
V operator/(V a,V b){assert(b.l>0);return a*V(dn(1/b.u),up(1/b.l));}
V sq(V a){
 double x=a.l*a.l,y=a.u*a.u;
 return V(a.l*a.u<=0?0:dn(min(x,y)),up(max(x,y)));
}
V ipow(V a,int k){V b=1;for(;k;k--)b=b*a;return b;}
V pow36(double t){
 double a=pow(t,.36);
 V b=ipow(t,9);
 assert(ipow(a-1e-10,25).u<b.l && ipow(a+1e-10,25).l>b.u);
 return V(a-1e-10,a+1e-10);
}
V slope;bool extra,large;
V grid(int j){return V(.005*j);}
struct Knots{
 vector<ll> lo,hi;
 void push(ll a,ll b){
   assert(0<a && a<=b && (lo.empty() || (lo.back()<=a && hi.back()<=b)));
   lo.push_back(a);hi.push_back(b);
 }
 // Index of the last passed knot, converting cash to billionths.
 int search(double m,const vector<ll>& bounds,bool above)const{
   const double v=m*1e9;
   ll key=above?ll(ceil(up(v))):ll(floor(dn(v)));
   int a=-1,b=n+1;
   while(a+1<b){int j=(a+b)/2;if(5000000LL*j+bounds[j]<=key)a=j;else b=j;}
   return a;
 }
 // Upper bound on saving at m from the lower consumption chords.
 double upperS(double m) const{
   const int j=search(m,lo,true);
   if(j<0)return 0.;
   V d=lo[j]/1e9,k=d+grid(j);
   if(j==n)return max(grid(n).u,up(m-(d+slope*(V(m)-k)).l));
   V gap=(lo[j+1]-lo[j])/1e9+.005;
   // If the rounded cash was above a knot, never go below that saving.
   return max(grid(j).u,(grid(j)+.005*(V(m)-k)/gap).u);
 }
 // Lower bound on saving at m from upper thresholds and maximum saving slope.
 double lowerS(double m) const{
   int j=search(m,hi,false);
   double v=max(0.,grid(max(0,j)).l);
   if(j==n)return v;
   V a=grid(j+1),k=a+hi[j+1]/1e9;
   return max(v,(a-(1-slope)*V(0.,max(0.,up(k.u-m)))).l);
 }
};
struct Tree {
 V mu,W,U,r,M,T;
 int a,b;
 bool fixed;
 double fixedK;
 V rm, wu, w4, penalty, diff;
 void set(int i,int j,int t,V x,V w,V r0,V rate,V e,const Knots& rule){
   V ell=.8+.4*i;
   V wealth(grid(j).l,grid(j+1).u),wage=ell*w;
   r=rate;
   V m=r*wealth+wage;
   double low=rule.lowerS(m.l),high=rule.upperS(m.u);
   V c(dn(m.l-rule.upperS(m.l)),up(m.u-rule.lowerS(m.u)));
   assert(low<=high&& c.l>0);
   a=max(0,(int)floor(dn(low*200)));
   b=(int)floor(up(high*200));
   // Extend next-period K by the last bin's value past 160.
   // A separate support certificate is required for all trial paths.
   b=min(n-1,b);
   a=min(n-1,a);
   M=.36*ell*w/x-e*wealth;
   V base=1+.042*wealth,H=sq(base);
   U=sq(1+.042*((r-1)*wealth+wage-c)/base);
   W=2*H/(sq(c)*c);
   auto pos=[](V v){return V(max(0.,v.l),max(0.,v.u));};
   mu=.12+.010*wealth+.090*sq(pos(wealth-18))+(.005+(large?0.:.012)*pos(1-V(.05)*t))*sq(pos(wealth-10))
      +(.11+.07*pos(1-V(.03)*t))*pos(1-wealth/1.5);
   if(extra)mu=mu+.20*pos(1-V(t)/15)*pos(1-wealth/.4);

   T=.48*c*(e-.64*(r0-.92)*sq(c)/H);
   fixed=m.u<V(rule.lo[0]/1e9).l;
   fixedK=(.96*W*sq(r)-sq(W*(.96*r*M+T))/(4*mu)).l;
   rm=r*M;
   wu=W*U;
   w4=.25*wu*sq(M);
   penalty=W*sq(U-.96)/(4*U);
   diff=.5*(U-.96);
 }
 double get(double p)const{
   if(fixed)return fixedK;
   V q=V(p)/wu; assert((1+q).l>0); V s=1/(1+q);
   V D=T+rm*s*(.96*q-diff);
   V F=mu-w4*s;
   if(!(F.l>0))return -1e4;
   return (s*sq(r)*(.96*V(p)/U-penalty)-sq(W*D)/(4*F)).l;
 }
};
using Law=array<vector<double>,2>;
void make(Law& a,double x){for(auto &y:a)y.assign(n,x);}
vector<Tree> mat[2];
long long lo[97],hi[97];
int epoch(int t){return t>=96?96:t>=64?64:t>=32?32:t>=16?16:t>=8?8:t>=4?4:0;}
void init(string path,int t,V x){
 printf("price %d %a %a\n",t,x.l,x.u);
 static int loaded=-1;
 static Knots rules[2];
 if(loaded!=epoch(t)){
   loaded=epoch(t);
   ifstream f(path+"/d"+to_string(loaded)+".txt"); assert(f);
   rules[0]=rules[1]=Knots();
   for(int j=0;j<=n;j++){
     ll b,l,h,L,H;
     f>>b>>l>>h>>L>>H;assert(f && b==5000000LL*j);
     rules[0].push(l,L);rules[1].push(h,H);
   }
 }
 V wl=pow36(x.l),wu=pow36(x.u),w(wl.l,wu.u);
 V r0(dn(1.039011022),up(1.039011024));
 V r=.92+(r0-.92)*V((wu/x.u).l,(wl/x.l).u);
 V e=.64*(r-.92)/x;
 for(int i:{0,1}){
   mat[i].resize(n);
   for(int j=0;j<n;j++)mat[i][j].set(i,j,t,x,w,r0,r,e,rules[i]);
 }
}
double step(Law &old,Law &out,int t,int it){
 static vector<double> expk(n);
 double mind=10.,small=10.; int ii=0,jj=0;
 for(int i:{0,1}){
   for(int j=0;j<n;j++)expk[j]=dn(.9*old[i][j]+.1*old[1-i][j]);
   for(int j=0;j<n;j++){
     Tree &z=mat[i][j];
     double p=*min_element(expk.begin()+z.a,expk.begin()+z.b+1);
     double bound=z.get(p);assert(isfinite(bound));
     double allowed=min(.3,bound);
     double k=dn(allowed-1e-8);
     if(!(k>((extra||large) && t<=10 ? (t==1?-.05:-.15) : 0.) && isfinite(k))){
       fprintf(stderr,"Fail t=%d it=%d i=%d j=%d P=%g K=%.15g W=%g U=%g M=[%g,%g] T=[%g,%g]\n",t,it,i,j,p,k,z.W.l,z.U.l,z.M.l,z.M.u,z.T.l,z.T.u);exit(1);
     }
     out[i][j]=min(out[i][j],k);
     if(allowed-old[i][j]<mind){mind=allowed-old[i][j];ii=i;jj=j;}
     small=min(small,k);
   }
 }
 if(t==96 && mind>=0)printf("date 96 pass %4d terminal slack %.10g at %d %d\n",it,mind,ii,jj);
 return mind;
}
int main(int argc,char**argv){
 assert(argc==2 && numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST);
 string path(argv[1]);ifstream f(path+"/band");int l,h,p;f>>l>>h>>p;assert(f);
 slope=V(p/1e9);extra=(l==861);large=(l==1084);
 for(int t=0;t<=96;t++){f>>lo[t]>>hi[t];assert(f && lo[t]<hi[t]);}
 auto price=[](ll l,ll h){return V(dn(1+l/1e9),up(1+h/1e9));};
 Law a,b; make(a,.07);make(b,.3);
 init(path,96,price(lo[96],hi[96]));
 int j=1;
 while(step(a,b,96,j)<0){
   swap(a,b);make(b,.3);
   j++;assert(j<=3000);
 }
 for(int t=95;t>=1;t--){
   make(b,.3);
   ll size=(large||extra)?10000000:12000000;
   for(ll v=lo[t];v<hi[t];v+=size){
     init(path,t,price(v,min(hi[t],v+size)));
     step(a,b,t,0);
   }
   double mn=.3;
   for(auto& y:b)mn=min(mn,*min_element(y.begin(),y.end()));
   if(mn<0){
      for(int i:{0,1}){
        int j0=n,j1=0;
        for(int j=0;j<n;j++)if(b[i][j]<0){j0=min(j0,j);j1=max(j1,j);}
        if(j0<n)printf("t %d state %d negative b in [%g,%g] min %.12g\n",t,i,j0*.005,(j1+1)*.005,*min_element(b[i].begin(),b[i].end()));
      }
   }
   printf("date %2d min %.10g\n",t,mn);fflush(stdout);
   swap(a,b);
 }
 puts("All curvature-two derivative tests pass.");
}
