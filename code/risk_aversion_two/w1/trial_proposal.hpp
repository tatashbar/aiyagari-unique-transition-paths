// Proposal generation only. All tables must pass an independent verifier.
#pragma once
#include <bits/stdc++.h>
#include <cassert>
namespace Proposal {
using namespace std;
using arr=vector<double>;using vals=array<arr,2>;
double w(int i){return .8+.4*i;}
double mean2(double x,double y){return 1/sqrt(.9/(x*x)+.1/(y*y));}
struct pol {arr x;vals C;};
arr grid;
double loR=1.0390110223,hiR=1.0390110235;
double err=5e-13;
pol advance(const pol& next,bool up,double r,double y,double rr,const arr& extra={}){
 double g=sqrt(.96*rr);
 int nn=next.x.size();
 array<arr,2> M,D;
 for(int i=0;i<2;i++){
  auto &m=M[i],&d=D[i];
  m.resize(nn);d.resize(nn);
  for(int j=0;j<nn;j++)
   d[j]=mean2(next.C[i][j],next.C[1-i][j])/g;
  if(up){
   double prev=0;
   for(int j=0;j<nn;j++){
    double u=0;
    if(j+1<nn) {
     double dx=next.C[0][j+1]-next.C[0][j],dy=next.C[1][j+1]-next.C[1][j];double t=abs(dx*next.C[1][j]-dy*next.C[0][j])/(next.C[1][j]*next.C[0][j]);
     u=.094*max(d[j],d[j+1])*t*t;
    }
    d[j]+=max(u,prev);prev=u;
   }
  }
  for(int j=0;j<nn;j++){
   d[j]+=(up?1:-1)*err;m[j]=(d[j]+next.x[j]-y*w(i))/r;
   if(j&&m[j]<=m[j-1]){cerr<<"violation m"<<j<<"\n";exit(2);}
  }
  if(m.back()<110){cerr<<"overflow "<<m.back()<<"\n";exit(1);}
 }
 pol q;q.x=grid;while(q.x.back()>min(M[0].back(),M[1].back()))q.x.pop_back();
 // add kink
 for(int i=0;i<2;i++){
  auto &m=M[i];
  for(int h=0;h<nn-1;h++)if(m[h]>0&&m[h]<q.x.back()&&(h==0||abs((D[i][h+1]-D[i][h])/(m[h+1]-m[h])-(D[i][h]-D[i][h-1])/(m[h]-m[h-1]))>.002)){
    auto p=upper_bound(q.x.begin(),q.x.end(),m[h]);if(min(m[h]-p[-1],p[0]-m[h])>1e-6)q.x.insert(p,m[h]);
  }
 }
 for(int i=0;i<2;i++){
  auto &m=M[i],&d=D[i],&c=q.C[i];c.resize(q.x.size());
  int k=0;
  for(size_t j=0;j<q.x.size();j++){
   double x=q.x[j];
   while(m[k]<x)k++;
   c[j]=k?d[k]+(x-m[k])*(d[k]-d[k-1])/(m[k]-m[k-1]):r*x+y*w(i);
  }
  if(up){
   arr inc(c.size());
   int j=1;
   for(int h=0;h<nn;h++)if(m[h]>=0&&m[h]<=q.x.back()){
    while(m[h]>q.x[j])j++;
    double delta=d[h]-c[j]-(m[h]-q.x[j])*(c[j]-c[j-1])/(q.x[j]-q.x[j-1]);
    inc[j]=max(inc[j],delta);inc[j-1]=max(inc[j-1],delta);
   }
   for(size_t j=0;j<c.size();j++)c[j]=max(j?c[j-1]:0.,c[j]+inc[j]+err);
  }else for(auto& v:c)v-=err;
 }
 return q;
}
double val(const pol& q,int i,double x,int& k){
 k=max(1,k);
 while(k<(int)q.x.size()-1&&x>q.x[k])k++;
 return q.C[i][k]+(x-q.x[k])*(q.C[i][k]-q.C[i][k-1])/(q.x[k]-q.x[k-1]);
}
pol stationary(bool up,double r,int steps=650){
 pol p;
 p.x=grid;
 for(int i=0;i<2;i++)for(double x:grid)p.C[i].push_back(.85+.15*i+.041*x);
 for(int t=0;t<steps;t++){
  pol q=advance(p,up,r,1,r);
  p=move(q);
 }
 return p;
}

using Rows=vector<array<long long,3>>;
using Callback=void (*)(int,int,const Rows&);
void send(Callback receive,int id,int t,const pol& p){
 Rows rows(p.x.size());
 for(int j=0;j<int(p.x.size());j++)rows[j]={llround(p.x[j]*1e13),llround(p.C[0][j]*1e13),llround(p.C[1][j]*1e13)};
 receive(id,t,rows);
}
}
void propose(Proposal::Callback receive,int experiment){
 using namespace Proposal;
 int N=70000;
 grid.clear();
 for(int j=0;j<=N;j++)grid.push_back(expm1(log(151.)*j/N));
 pol ps[4];int id=0;
 for(double r:{loR,hiR}){
  for(bool up:{false,true}){
   err=5e-13;
   auto p=stationary(up,r);
   double sign=up?1:-1;
   for(int i=0;i<2;i++)for(auto &u:p.C[i])u+=sign*5e-10;
   ps[id]=p;
   send(receive,id++,-1,p);
  }
 }
 if(experiment<0)return;
 ifstream f(experiment?"minus.txt":"plus.txt");arr v;long long y;while(f>>y)v.push_back(y/1e12);
 assert(!v.empty());int T=v.size();v.push_back(0.);
 for(bool up:{false,true}){
  double sign=up?1:-1;
  double R=up?loR:hiR;
  auto rate=[R](double v){return .92+(R-.92)*pow(1+v,-.64);};
  auto p=ps[up?1:2];
  for(int i=0;i<2;i++)for(int k=0;k<(int)p.x.size();k++)p.C[i][k]+=sign*(p.x[k]*(hiR-loR)+1e-11);
  err=3e-11;
  for(int t=T-1;t>=0;t--){
    p=advance(p,up,rate(v[t])+sign*1.27e-9,pow(1+v[t],.36),rate(v[t+1]));
    send(receive,4+up,t,p);
  }
 }
}
