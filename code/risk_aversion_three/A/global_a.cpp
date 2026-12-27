// Gamma 3, method A. See NOTES.md. Input is the directory of certified tables.
#include "env.hpp"
const double INF=1e50;
double low(I x,int sign){return sign>0?x.l:-x.h;}
double high(I x,int sign){return sign>0?x.h:-x.l;}
double line(double a,double b,double c,double l,double h){
 double value=dn(dn(dn(a*l)+b)*l);value=dn(value+c);
 if(h<INF)value=min(value,dn(dn(dn(dn(a*h)+b)*h)+c));
 else assert(a>0);
 if(a>0&&dn(dn(2*a*l)+b)<=0&&(h==INF||up(up(2*a*h)+b)>=0))
  value=min(value,dn(c-up(up(b*b)/(4*a))));
 return value;
}
double box(double a,double b,double c,double d,double e,double f,double l,double u,double q,double w){
 if(l>u||q>w)return 0;
 assert(a>0&&l>=0&&q>=0);
 I det=4*pt(a)*c-sq(pt(b));
 if(det.l<=0&&(w==INF||u==INF))return INF;
 double m=0;
 for(auto z:{l,u})if(z<INF)
  m=min(m,line(c,dn(dn(b*z)+e),dn(dn(dn(dn(a*z)+d)*z)+f),q,w));
 for(auto x:{q,w})if(x<INF)
  m=min(m,line(a,dn(dn(b*x)+d),dn(dn(dn(dn(c*x)+e)*x)+f),l,u));
 if(det.h>0){
  if(det.l<=0)return INF;
  I nz=pt(b)*e-2*pt(c)*d,nq=pt(b)*d-2*pt(a)*e;
  if(nz.h>=dn(det.l*l)&&nz.l<=up(det.h*u)&&nq.h>=dn(det.l*q)&&nq.l<=up(det.h*w))
   m=min(m,(pt(f)+(nz*d+nq*e)/(2*det)).l);
 }
 return -m;
}
struct Params{I k,dk,h,tau,m;int depth;};
struct Test{
 const Price &p;const Asset &s;
 Params t; I M,G,scale,v,Y,U,reduction; int sv;
 double best=0;
 Test(const Price& pr,const Asset& a,Params t):p(pr),s(a),t(t){
  M=p.f*s.ell-p.e*s.b;G=t.h*p.e*s.c*s.V;
  scale=s.H/(sq(sq(s.c))*t.h*p.e*t.tau*S);
  sv=p.v.h>0?1:-1;v=sv==1?p.v:-p.v;
  assert(v.l>=0&&v.h>0);
  U=s.U;Y=s.ell*p.w;
  reduction=pt(0);
  // Spend at most .37 of the available Euler slack on the one-sided correction.
  if(s.Dc.l>0 && s.V.l>0){
   I allowable=.37*s.Dc*U*p.r*cb(s.c);
   I needed=t.h*p.e*s.V*v;
   double fraction=sv>0?1.:min(1.,(allowable/pt(needed.h)).l);
   assert(fraction>=0&&fraction<=1);reduction=pt(fraction);
  }
 }
 double eval(double l,double h,bool inv){
  // u is the smaller of the consumption ratio and its reciprocal.
  // d is eta, sm is eta times the consumption ratio.
  I u(l,h),o=1,d=inv?u:o,sm=inv?o:u,den=o+u+sq(u);
  I amount=s.c*sm;
  I cap1=(amount-(s.i?.954:.783)*d)/(s.i?.0311:.044);
  I cap2=(amount-(s.i?1.008:.969)*d)/.025;
  I req=(amount-Y*d)/p.r;
  I X=I(max(0.,req.l),max(cap1.h,cap2.h))-s.b*d;
  if(X.l>X.h)return 0;
  I dist=s.c*(o-u);
  double zl=max(0.,dn(dist.l/v.h)),zh=v.l==0?INF:up(dist.h/v.l);
  auto avg=[&](Triple w){
   if(inv)swap(w.a,w.c);
   return w.b+((w.a-w.b)+sq(u)*(w.c-w.b))/den;
  };
  // Each weighted mean is bounded before taking a common lower coefficient.
  I P=pt(min(avg(s.p[0]).l,avg(s.p[1]).l));
  assert(P.l>0);
  I T=avg({p.T0,p.T1,p.T2});
  I K=(t.k+t.dk)*U*P;
  I A=U+K,B=p.r*(t.h-U-2*K);
  I C=p.r*(t.k*(U*P*p.r-t.h*T)+t.dk*U*P*p.r);
  I D=-(U+2*K)*M*d, E=2*K*p.r*M*d, F=K*sq(M*d);
  I coef=(inv?o:cb(u))/den;
  I shift=reduction*G*coef/p.r;
  E=E+(o-reduction)*G*coef;
  D=D+shift; F=F-shift*M*d;
  int sz=inv?1:-1;
  double res=0;
  for(int sx:{-1,1}){
   if(high(X,sx)<0)continue;
   double xl=max(0.,dn(low(X,sx)/v.h));
   double xh=v.l==0?INF:up(high(X,sx)/v.l);
   double loss=box(A.l,low(B,sz*sx),C.l,low(D,sv*sz),low(E,sv*sx),F.l,zl,zh,xl,xh);
   res=max(res,loss);
  }
  if(res==0)return 0;
  if(res>=INF||l==0)return INF;
  return (pt(res)*scale*den/(inv?u:cb(u))).h;
 }
 void visit(double l,double h,bool inv,int n){
  double value=eval(l,h,inv);assert(isfinite(value)&&value>=0);
  if(value<=best)return;
  if(n>0&&value>best*1.04+.003){
   double m=(l+h)/2;
   visit(m,h,inv,n-1);visit(l,m,inv,n-1);
   return;
  }
  best=value;
 }
 double run(){
  for(bool inv:{true,false})visit(0,1,inv,t.depth);
  return best;
 }
};
Z compute(vector<Asset> people[2],vector<Slice> parts[2],Price &p,Params t){
 W total=0;
 for(int i:{0,1}){
  vector<Z> values;
  for(auto &a:people[i]){
   Test test(p,a,t);double cost=test.run();
   if(cost>1.e7||!isfinite(cost)){
    cerr<<"failed "<<i<<" "<<a.b.l<<" "<<a.c.l<<" "<<a.U.l<<" "<<a.U.h<<" "<<p.v.l<<" "<<p.v.h<<endl;
    abort();
   }
   values.push_back(Z(ceil(up(cost*1e9))));
  }
  W partial=0;
  for(auto &slice:parts[i]){
   assert(slice.h<(int)values.size());
   partial+=W(slice.mass)*(*max_element(values.begin()+slice.l,values.begin()+slice.h+1));
  }
  total+=partial;
 }
 assert(total>=0 && total<W(MASS)*1000000000);
 return Z((total+MASS-1)/MASS);
}
void verify(string path,int E,int end,int kt,int delta){
 readTables(path,E);
 vector<int> grid={0,1};
 for(int u=5;u<16000;u+=u<2000?5:u<4000?15:40)grid.push_back(u);
 grid.push_back(16000);
 vector<Slice> parts[2];for(int i:{0,1})parts[i]=slices(grid,i);
 I range=band[E];
 for(int j=E+1;j<=end;j++){
  range.l=min(range.l,band[j].l);range.h=max(range.h,band[j].h);
 }
 Market future(range);
 Params t;t.m=.037;t.tau=.870;t.depth=9;
 t.k=I(kt,kt+max(0,end-E-1)*delta)/1000000;t.dk=I(delta)/1000000;
 assert(t.k.l>0&&(t.k+t.dk).h<.011);
 Z worst=0;int wx=0,wv=0;
 for(int ix=0;ix<2;ix++){
  auto cut=[&](int a){return pt(range.l)+(pt(range.h)-pt(range.l))*a/2;};
  I x(cut(ix).l,cut(ix+1).h);
  Market current(x);
  cout<<"x "<<E<<" "<<ix<<" "<<hexfloat<<x.l<<" "<<x.h<<defaultfloat<<"\n";
  vector<Asset> people[2];
  for(int i:{0,1})for(int j=1;j<(int)grid.size()&&law[grid[j-1]].u[i];j++)
    people[i].emplace_back(i,grid[j-1],grid[j],current,future,t.m,t.tau);
  // v = rival minus reference. The interval endpoints are recorded exactly.
  int l=int(floor((I(.944)-pt(x.h)).l*1000));
  int u=int(ceil((I(1.343)-pt(x.l)).h*1000));
  for(int a=int(floor(l/10.))*10;a<u;a+=10){
   I v(I(a).l/1000,I(a+10).h/1000);
   v.l=a==0?0:dn(v.l);v.h=a+10==0?0:up(v.h);
   Price pr(x,v);
   int H=v.h<.035?9990:v.h<.16?10015:10060;
   t.h=H==9990?I(.999):H==10015?I(1.0015):I(1.006);
   Z y=compute(people,parts,pr,t);
   if(y>worst){worst=y;wx=ix;wv=a;}
   cout<<"v "<<E<<" "<<ix<<" "<<hexfloat<<v.l<<" "<<v.h<<defaultfloat<<" "<<H<<" "<<y<<"\n";
  }
 }
 assert(0<worst&&worst<1000000000);
 cout<<"epoch "<<E<<" k "<<kt<<" dk "<<delta<<" upper/1e9 "<<worst<<" x "<<wx<<" v "<<wv<<endl;
}
int main(int argc,char**argv){
 assert((argc==2||argc==3)&&fegetround()==FE_TONEAREST);
 string path=argv[1];readBand(path);
 assert(s0>=947&&s1<=1180&&s0<=s1);
 int dates[]={0,4,8,16,32,64,96,96},steps[]={70,55,40,26,12,6,0};
 int kt=5500,n=0;
 for(int j=0;j<7;j++){
  if(argc==2||argv[2]==to_string(dates[j])){
   verify(path,dates[j],dates[j+1],kt,steps[j]);n++;
  }
  kt+=steps[j]*(dates[j+1]-dates[j]);
 }
 assert(kt==7312&&n==(argc==2?7:1));
}
