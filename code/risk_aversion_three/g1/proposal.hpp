// Proposal only; every proposed inequality is checked independently.
#pragma once
#include<bits/stdc++.h>
namespace Proposal {
using namespace std;
using V=vector<double>;
struct Pol{V x;V c[2];};
using Rows=vector<array<long long,3>>;
double wage(int i){return .8+.4*i;}
double threshold(double a,double b,double r){
 return cbrt(1./(.96*r*(.9/(a*a*a)+.1/(b*b*b))));
}
void step(Pol& p,const Pol& q,bool up,double r,double w,double R,const V& grid,double tol){
 static V d[2],x[2],extra,inc;
 int n=q.x.size();
 double sign=up?1.:-1.;
 extra.clear();
 for(int i=0;i<2;i++){
  V& y=d[i];V& z=x[i]; y.resize(n);z.resize(n);
  const V& a=q.c[i];const V& b=q.c[1-i];
  for(int j=0;j<n;j++){
#ifndef CHECK_TRIAL
   y[j]=threshold(a[j],b[j],R);
#else
   double u=a[j]/b[j], t=.96*R*(.9+.1*u*u*u), delta=t-1;
   double root=1+delta*(-1./3+delta*(2./9-delta*14./81));
   for(int m=0;m<3;m++)root+=root*((1-t*root*root*root)/3);
   y[j]=a[j]*root;
#endif
#ifdef CHECK_TRIAL
   double A=a[j],B=b[j],Y=y[j];
   assert(abs(Y*Y*Y*(.96*R*(.9/(A*A*A)+.1/(B*B*B)))-1)<1e-14);
#endif
  }
  double prev=0,ell=w*wage(i);
  for(int j=0;j<n;j++){
   double m=0;
   if(up&&j+1<n){
    double t=(a[j+1]-a[j])/a[j]-(b[j+1]-b[j])/b[j];
    m=.1251*y[j+1]*t*t;
   }
   y[j]+=max(m,prev)+sign*tol;prev=m;
   if(j)y[j]=max(y[j],y[j-1]);
   z[j]=(q.x[j]+y[j]-ell)/r;
   if(j)assert(z[j]>z[j-1]+1e-8);
  }
  if(z[0]>0)extra.push_back(z[0]);
  for(int j=1;j<n-1&&z[j]<12;j++){
   if(z[j]>0&&abs((y[j+1]-y[j])/(z[j+1]-z[j])-(y[j]-y[j-1])/(z[j]-z[j-1]))>.002)
    extra.push_back(z[j]);
  }
 }
 double top=min(x[0].back(),x[1].back())-1e-10;
 assert(top>80);
 sort(extra.begin(),extra.end());
 p.x.clear();p.x.reserve(grid.size()+extra.size());int k=0;
 for(double b:grid){
  if(b>top)break;
  while(k<(int)extra.size()&&extra[k]<b){
   if(b-extra[k]>1e-6&&extra[k]-p.x.back()>1e-6)p.x.push_back(extra[k]);
   k++;
  }
  p.x.push_back(b);
 }
 int N=p.x.size();
 assert(p.x.back()>80);
 for(int i=0;i<2;i++){
  V& c=p.c[i];c.resize(N);
  const V& y=d[i];const V& z=x[i];
  int k=0;
  for(int h=0;h<N;h++){
   double a=p.x[h];while(z[k]<a)k++;
   c[h]=k?y[k]+(a-z[k])*(y[k]-y[k-1])/(z[k]-z[k-1]):r*a+w*wage(i);
  }
  if(up){
   inc.assign(N,0);k=1;
   for(int j=0;j<n&&z[j]<=p.x.back();j++)if(z[j]>=0){
    while(z[j]>p.x[k])k++;
    double u=y[j]-c[k]-(z[j]-p.x[k])*(c[k]-c[k-1])/(p.x[k]-p.x[k-1]);
    inc[k]=max(inc[k],u);inc[k-1]=max(inc[k-1],u);
   }
   for(int h=0;h<N;h++){
    c[h]=max(h?c[h-1]:0.,c[h]+inc[h]+2*tol);
    assert(h==0||c[h]-c[h-1]<2*(p.x[h]-p.x[h-1]));
   }
  }else for(int h=0;h<N;h++){
   c[h]-=2*tol;
   if(h)assert(c[h]>=c[h-1]&&c[h]-c[h-1]<2*(p.x[h]-p.x[h-1]));
  }
  assert(c.front()>.75&&c.back()<8);
 }
}
}
void propose(void (*receive)(int,const Proposal::Rows&)){
 using namespace Proposal;
 V grid;int n=62000;
 for(int j=0;j<=n;j++)grid.push_back(expm1(log(101.)*j/n));
 grid.back()=100;
 int id=0;
 for(double r:{1.0373476752,1.0373476780}){
  for(bool up:{false,true}){
   Pol p,q;p.x=grid;
   for(int i:{0,1})for(double x:grid)p.c[i].push_back(.85+.15*i+.04*x);
   for(int t=0;t<650;t++){step(q,p,up,r,1,r,grid,5e-13);swap(p,q);}
   Rows rows(p.x.size());
   for(int j=0;j<int(p.x.size());j++)rows[j]={llround(p.x[j]*1e13),llround((p.c[0][j]+(up?5e-10:-5e-10))*1e13),llround((p.c[1][j]+(up?5e-10:-5e-10))*1e13)};
   receive(id++,rows);
  }
 }
}
