#include "common.hpp"
void verify(const Pol&p,bool up,D r,int id){
 for(int i=0;i<2;i++){
  int n=p.x.size();vector<D> d(n),x(n);
  D inc=.8L+.4L*i,sign=up?1:-1;
  for(int j=0;j<n;j++){
   D a=p.c[i][j],b=p.c[1-i][j],t=.96L*r*(.9L/(a*a*a)+.1L/(b*b*b));
   d[j]=cbrtl(1/t);assert(fabsl(t*d[j]*d[j]*d[j]-1)<1e-16L);
  }
  D prev=0;
  for(int j=0;j<n;j++){
   D m=0;
   if(up&&j+1<n){
    D a=p.c[i][j],b=p.c[1-i][j],A=p.c[i][j+1],B=p.c[1-i][j+1],g=fabsl(A/a-B/b);
    m=.12501L*d[j+1]*g*g;
   }
   d[j]+=sign*1e-13L+max(prev,m);prev=m;
   x[j]=(D(p.x[j])+d[j]-inc)/r;
   assert(!j||(x[j]-x[j-1]>1e-8L&&d[j]>d[j-1]));
  }
  assert(x.back()>p.x.back()+1e-12L);
  D margin=1,where=0;int k=0;
  for(int j=0;j<n;j++){
   D b=p.x[j],u=p.c[i][j];while(x[k]<b)k++;
   D y=k?d[k]+(b-x[k])*(d[k]-d[k-1])/(x[k]-x[k-1]):r*b+inc;
   D m=sign*(u-y);if(m<margin)margin=m,where=b;
  }
  k=1;
  for(int j=0;j<n;j++){
   D b=x[j];if(b<0||b>p.x.back())continue;while(p.x[k]<b)k++;
   D c=p.c[i][k]+(b-p.x[k])*(p.c[i][k]-p.c[i][k-1])/(p.x[k]-p.x[k-1]);
   D m=sign*(c-d[j]);if(m<margin)margin=m,where=b;
  }
  cerr<<id<<" "<<i<<" margin "<<margin<<" where "<<where<<"\n";assert(margin>1e-13L);
 }
}
void check(int id,const Rows& data){
 Pol& p=stat[id];
 for(auto row:data){
  D x=row[0]/1e13L;assert(x<=100&&(p.x.empty()?x==0:x>p.x.back()+1e-7L));p.x.push_back(x);
  for(int i=0;i<2;i++){
   D y=row[i+1]/1e13L;
   assert(y>.75&&y<8&&(p.c[i].empty()||y>p.c[i].back()+1e-13L));
   if(!p.c[i].empty())assert(y-p.c[i].back()<1.99L*(x-p.x[p.x.size()-2]));
   p.c[i].push_back(y);
  }
 }
 assert(data.back()[0]==1000000000000000LL);
 verify(p,id%2,id<2?Rl:Rh,id);
}
void compare(int id){
 bool upper=!(id%2);D r=id<2?Rl:Rh;
 Law l;for(int i=0;i<2;i++)l[i].push_back({upper?100.:0.,.5});
 for(int j=1;j<=H;j++){
  l=push(l,stat[id],upper,r,1.);
  if(j%1200==0)cerr<<id<<" step "<<j<<" gap "<<mean(l)-.5625L/(r-.92L)<<"\n";
 }
 D gap=mean(l)-.5625L/(r-.92L);
 cout<<"station "<<id<<" gap "<<setprecision(12)<<gap<<"\n"<<flush;
 if(id==0)assert(gap<-H*eps);
 if(id==3)assert(gap>H*eps);
 if(id==1||id==2)base[upper]=move(l);
}
int main(){
 env();ifstream f("witness",ios::binary);
 for(int id=0;id<4;id++){
  int n;assert(f.read((char*)&n,sizeof(n))&&n>1000&&n<100000);
  Rows rows(n);assert(f.read((char*)rows.data(),n*sizeof(rows[0])));check(id,rows);
 }
 meshgrid(52000);
 for(int id:{0,3,1,2})compare(id);
 ofstream g("cache",ios::binary);
 auto put=[&](const auto &z){int j=z.size();g.write((const char*)&j,sizeof j);g.write((const char*)z.data(),sizeof(z[0])*z.size());};
 for(int u=0;u<=1;u++){
  auto& p=stat[u?2:1];put(p.x);put(p.c[0]);put(p.c[1]);
  for(int i=0;i<2;i++)put(base[u][i]);
 }
 assert(g);
}
