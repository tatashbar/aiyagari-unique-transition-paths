// Independent outward-rounded check for curvature-three derivative inequality.
// Compile g++ -O3 -static -std=c++17 -ffp-contract=off g3.cpp -o g3
// Run ./g3 path-to-directory-of-dT.txt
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
V slope;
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
V cube(V x){return x*x*x;}
V pos(V x){return V(max(0.,x.l),max(0.,x.u));}
V clamp(V z,double l,double u){return V(clamp(z.l,l,u),clamp(z.u,l,u));}
using Law=array<vector<double>,2>;
void fillK(Law& a,double x){for(auto&v:a)v.assign(n,x);}
int epoch(int t){return t>=96?96:t>=64?64:t>=32?32:t>=16?16:t>=8?8:t>=4?4:0;}
ll lo[97],hi[97];
V price(ll l,ll h){return V(dn(1+l/1e9),up(1+h/1e9));}
struct Shocks {
 V w,r,x,e,Rs=V(dn(1.03734765),up(1.03734771)),u;
 explicit Shocks(V X):x(X){
   V a=pow36(x.l),b=pow36(x.u);
   w=V(a.l,b.u);u=V((b/x.u).l,(a/x.l).u);
   r=.92+(Rs-.92)*u;e=.64*(r-.92)/x;
 }
};
Knots table[97][2];
void read(string path){
 ifstream in(path+"/band");int l,h,p;in>>l>>h>>p;assert(in && p==36000000);
 for(int t=0;t<=96;t++){
   in>>lo[t]>>hi[t];assert(in && lo[t]<hi[t]);
   if(epoch(t)!=t)continue;
   ifstream f(path+"/d"+to_string(t)+".txt");assert(f);
   for(int j=0;j<=n;j++){
     ll b,a,c,A,C;f>>b>>a>>c>>A>>C;assert(f && b==5000000LL*j);
     table[t][0].push(a,A);table[t][1].push(c,C);
   }
 }
}
V consumption(V m,const Knots &rule){
  return V(dn(m.l-rule.upperS(m.l)),up(m.u-rule.lowerS(m.u)));
}
V bin(int j){return V(grid(j).l,grid(j+1).u);}

struct Row{
 V W,U,r,M,T,rm,penalty,diff,cost,loss,r2;
 int a,b;
 bool corner;
 double cornerK;
 void set(int i,int j,const Shocks& p,const Knots& rule){
   V ell=.8+.4*i,wealth=bin(j),wage=ell*p.w;
   r=p.r;
   V m=r*wealth+wage;
   double low=rule.lowerS(m.l),high=rule.upperS(m.u);
   V c=consumption(m,rule);
   assert(low<=high && c.l>0);
   a=clamp((int)floor(dn(low*200)),0,n-1);
   b=clamp((int)floor(up(high*200)),0,n-1);
   assert(a<=b);
   M=.36*ell*p.u-p.e*wealth;
   V base=1+.041*wealth,H=cube(base);
   U=cube(1+.041*((r-1)*wealth+wage-c)/base);
   W=3*H/sq(sq(c));
   V mu=.14+.016*wealth+(.075*sq(pos(wealth-16))+.006*sq(pos(wealth-10)))+.14*pos(1-wealth/1.5);
   cost=mu/W;
   T=.32*c*(p.e-.64*(p.Rs-.92)*cube(c)/H);
   corner=m.u<V(rule.lo[0]/1e9).l;
   cornerK=(.96*sq(r)-sq(.96*r*M+T)/(4*cost)).l;
   rm=r*M;
   loss=.25*U*sq(M);
   penalty=sq(U-.96)/(4*U);
   diff=.5*(U-.96);
   r2=sq(r);
 }
 // The scalar proposal is never a proof.
 double propose(double q)const{
   if(corner)return cornerK;
   double s=1/(1+q),a=s*(.96*q-diff.u),b=s*(.96*q-diff.l);
   double d=max(abs(T.l+min({rm.l*a,rm.u*a,rm.l*b,rm.u*b})),abs(T.u+max({rm.l*a,rm.u*a,rm.l*b,rm.u*b})));
   double F=cost.l-loss.u*s;
   if(F<=0)return -1e4;
   return s*r2.l*(.96*q-penalty.u)-d*d/(4*F);
 }
 double verify(double v)const{
   if(corner)return cornerK;
   assert(v>=0);
   V q=v,s=1/(1+q);
   V D=T+rm*s*(.96*q-diff);
   V F=cost-loss*s;
   if(!(F.l>0))return -1e4;
   return (s*r2*(.96*q-penalty)-sq(D)/(4*F)).l;
 }
};
vector<Row> cells[2];
void init(int t,V x){
 slope=t>62?.037:.036;
 Shocks p(x);
 for(int i:{0,1}){
   cells[i].resize(n);
   for(int j=0;j<n;j++)cells[i][j].set(i,j,p,table[epoch(t)][i]);
 }
}
struct LRange{
 double l,h,LA[2],LB[2],HA[2],HB[2];
};
vector<LRange> ratios(n);
double nextRate;
void prepare(int t){
 t=min(t,96);slope=t>62?.037:.036;
 Shocks p(price(lo[t],hi[t]));
 nextRate=(.96*p.r).u;
 for(int j=0;j<n;j++){
   V c[2];
   for(int i:{0,1})c[i]=consumption(p.r*bin(j)+(.8+.4*i)*p.w,table[epoch(t)][i]);
   V v=c[1]/c[0];auto& R=ratios[j];R.l=max(v.l,1.);R.h=min(v.u,1.5);assert(R.l<=R.h);
   for(int i:{0,1}){
     double a=i?.1:.9;
     auto calc=[&](double t,double &A,double &B){
       double y=nextRate*(1-a+a*t*t*t),f=1/(y*cbrt(y));A=a*t*t*t*t*f;B=(1-a)*f;
     };
     calc(R.l,R.LA[i],R.LB[i]);calc(R.h,R.HA[i],R.HB[i]);
   }
 }
}
double verifyQ(int i,int j,double kl,double kh){
 V p=i?.1:.9;
 const auto& row=ratios[j];
 V v=clamp(V(kh)/kl,row.l,row.h);
 V y=nextRate*(1-p+p*cube(v));
 double root=cbrt(y.u)+1e-10;
 assert(cube(root).l>y.u);
 return ((p*sq(sq(v))*kl+(1-p)*kh)/(y*root)).l;
}
double guessQ(int i,int j,double kl,double kh){
 const auto& a=ratios[j];double v=kh/kl;
 if(v<=a.l)return a.LA[i]*kl+a.LB[i]*kh;
 if(v>=a.h)return a.HA[i]*kl+a.HB[i]*kh;
 double p=i?.1:.9;
 double y=nextRate*(1-p+p*v*v*v);
 return kh/(nextRate*cbrt(y));
}
Law qs;
void makeQ(const Law& old,bool verify){
 for(int i:{0,1}){
   qs[i].resize(n);
   for(int j=0;j<n;j++){
     double a=old[0][j],b=old[1][j];
     assert(a>0&&b>0);
     qs[i][j]=verify?verifyQ(i,j,a,b):guessQ(i,j,a,b);
   }
 }
}
double step(const Law &old,Law &out,int t,bool verify,double eps){
 double mind=10.;
 for(int i:{0,1})for(int j=0;j<n;j++){
     Row &z=cells[i][j];
     double q=*min_element(qs[i].begin()+z.a,qs[i].begin()+z.b+1);
     double bound=verify?z.verify(q):z.propose(q);
     assert(isfinite(bound));
     double allowed=min(.25,dn(bound));
     double k=dn(allowed-eps);
     if(!(k>0)){
       fprintf(stderr,"Fail t=%d i=%d b=%g q=%g k=%.15g W=%g U=%g M=[%g,%g] T=[%g,%g] cost=%g F=%g\n",t,i,.005*j,q,k,z.W.l,z.U.l,z.M.l,z.M.u,z.T.l,z.T.u,z.cost.l,z.cost.l-z.loss.u/(1+q));exit(1);
     }
     out[i][j]=min(out[i][j],k);
     mind=min(mind,allowed-old[i][j]);
 }
 return mind;
}
int main(int argc,char**argv){
 assert(argc==2&&numeric_limits<double>::is_iec559&&fegetround()==FE_TONEAREST);
 read(argv[1]);
 Law a,b;fillK(a,.25);
 prepare(96);init(96,price(lo[96],hi[96]));
 for(int j=1;;j++){
   assert(j<=6000);
   makeQ(a,false);fillK(b,.25);
   double gap=step(a,b,96,false,1e-8);

   if(gap>=1e-10){
     makeQ(a,true);fillK(b,.25);
     double verified=step(a,b,96,true,1e-8);
     if(verified>0){printf("terminal %d min slack %.12g\n",j,verified);break;}
   }
   swap(a,b);
 }
 for(int t=95;t>=1;t--){
   prepare(t+1);makeQ(a,true);fillK(b,.25);
   const ll size=8000000;
   for(ll v=lo[t];v<hi[t];v+=size){
      init(t,price(v,min(hi[t],v+size)));
      step(a,b,t,true,1e-8);
   }
   double mn=.25;
   for(auto&y:b)mn=min(mn,*min_element(y.begin(),y.end()));
   printf("date %d min k %.11g\n",t,mn);fflush(stdout);
   swap(a,b);
 }
 puts("All derivative tests pass.");
}
