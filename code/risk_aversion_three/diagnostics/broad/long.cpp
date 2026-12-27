// Exact integer outer envelopes. Run inside the band directory.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
using I=long long;
using W=__int128_t;
constexpr I P=1000000000,STEP=P/200;
I slope=37000000,p=slope,rl=117347650,rh=117347710;
constexpr int N=32000;
inline I dn(W a,I b=P){return a/b;}
inline I up(W a,I b=P){return (a+b-1)/b;}
inline W cube(I a){return W(a)*a*a;}
inline I root(W a){
 I y=cbrt((double)a);
 while(cube(y)>a)--y;while(cube(y+1)<=a)++y;return y;
}
inline I mean3(I a,I b,bool hi){
 if(a<=0||b<=0)return 0;
 constexpr W V=W(P)*P*P*P*9;
 W f=V/cube(a),g=V/cube(b);
 return root(V*10/(9*f+g+(hi?0:10)))+hi;
}
struct Price{
 I w,Wg,r,R,g,G;
 Price(I x){
  auto bound=[](I a,int n,bool hi){W z=W(P)*100000;for(int j=0;j<n;j++)z=(z*a+(hi?P-1:0))/P;return z;};
  w=pow((double)x/P,.36)*P;
  while(bound(w,25,true)>bound(x,9,false))w--;
  Wg=w+1;while(bound(Wg,25,false)<=bound(x,9,true))Wg++;
  r=920000000+dn(W(rl)*w,x);R=920000000+up(W(rh)*Wg,x);
  g=root(W(24)*P*P*r/25);G=root(W(24)*P*P*R/25)+1;
  assert(p%1000000==0&&cube((P-p)/1000000)*r*r>=cube(P)*96/100); // replace by exact reduced comparison
 }
 I low(int i,I a)const{return w*(4+2*i)/5+dn(W(r)*a);}
 I high(int i,I a)const{return up(Wg*(4+2*i),5)+up(W(R)*a);}
};
struct Box{
 I m,h;Price k[2];
 Box(I a,I b):m(up(60*W(b-a)*(b-a),100*P)),h(up(W(b-a)*(b-a),500*P)),k{Price(P+a),Price(P+b)}{}
};
struct Row{
 I d[N+1];
 I lo(I m,int& j) const{
  while(j<=N&&d[j]+STEP*j<m)++j;
  if(!j)return m;
  if(j>N)return d[N]+dn(W(p)*(m-d[N]-N*STEP));
  return m-j*STEP+dn(W(STEP)*(d[j]+STEP*j-m),d[j]-d[j-1]+STEP);
 }
 I hi(I m,int& j) const{
  while(j<=N&&d[j]+STEP*j<=m)++j;
  if(!j)return m;
  if(j>N)return m-N*STEP;
  return m-max((j-1)*STEP,j*STEP-up(W(P-p)*(d[j]+STEP*j-m)));
 }
};
struct Tab{
 Row l[2],u[2];
 void init(){
  for(int i:{0,1})for(int j=0;j<=N;j++){l[i].d[j]=0;u[i].d[j]=200*P;}
 }
 void back(Tab& from,const Box& z){
  int kl[2][2]={},ku[2]={};
  for(int j=0;j<=N;j++){
   I a=STEP*j,c[2][2],d[2];
   for(int i:{0,1}){
    I m[2]={z.k[0].high(i,a),z.k[1].high(i,a)},y=max(m[0],m[1]);
    I cup=from.u[i].hi(y,ku[i]);d[i]=0;
    for(int k:{0,1}){
     I b=from.l[i].lo(z.k[k].low(i,a)-z.m,kl[i][k]);
     c[k][i]=dn(W(P)*b,z.k[k].G+z.h);
     d[i]=max(d[i],up(W(P)*(cup-dn(W(p)*(y-m[k]))),z.k[k].g));
    }
   }
   for(int i:{0,1}){
    I v=min(mean3(c[0][i],c[0][1-i],false),mean3(c[1][i],c[1][1-i],false));
    l[i].d[j]=max(j?l[i].d[j-1]:0LL,v-5);
    u[i].d[j]=max(j?u[i].d[j-1]:0LL,mean3(d[i],d[1-i],true)+5);
    assert(l[i].d[j]<=u[i].d[j]&&u[i].d[j]<=200*P);
   }
  }
 }
 void anchor(const Box& z){
  static Tab tmp;init();
  for(int t=0;t<500;t+=2){tmp.back(*this,z);back(tmp,z);}
 }
 void print(int t){
  string path="d"+to_string(t)+".txt";ofstream f(path);assert(f);
  for(int j=0;j<=N;j++)f<<STEP*j<<" "<<l[0].d[j]<<" "<<l[1].d[j]<<" "<<u[0].d[j]<<" "<<u[1].d[j]<<'\n';
  for(int i:{0,1}){cerr<<t<<" "<<i;for(int j:{0,200,1000,2000,4000,12000,32000})cerr<<" "<<l[i].d[j]*1./P<<":"<<(u[i].d[j]-l[i].d[j])*1./P;cerr<<endl;}
 }
};
Tab steady,T[97];
I L[97],U[97];int s0,s1;
Box price(int t){return Box(L[t],U[t]);}
void setup(){
 cin>>s0>>s1>>slope;
 for(int t=0;t<=96;t++)cin>>L[t]>>U[t];assert(cin&&s0<s1);
 steady.anchor(Box(0,0));steady.print(-1);
 T[96].anchor(price(96));T[96].print(96);
 for(int t=95;t>=0;t--){if(t==94)p=slope;T[t].back(T[t+1],price(t+1));}
 for(int i:{0,4,8,16,32,64}){
   static Tab q;q=T[i];
   for(int t=i+1;t<=(i==0?4:min(96,i*2));t++)for(int j=0;j<=N;j++)for(int k=0;k<2;k++){
    q.l[k].d[j]=min(q.l[k].d[j],T[t].l[k].d[j]);q.u[k].d[j]=max(q.u[k].d[j],T[t].u[k].d[j]);
   }
   q.print(i);
 }
}

constexpr int M=160000;constexpr I HALF=50000000000000000LL;
struct Q{
 I v[2][M+1];
 void init(bool high,int top){for(int i:{0,1})for(int j=0;j<=M;j++)v[i][j]=j<=(high?top:0)?HALF:0;}
 void join(const Q& q,bool hi){for(int i:{0,1})for(int j=0;j<=M;j++)v[i][j]=hi?max(v[i][j],q.v[i][j]):min(v[i][j],q.v[i][j]);}
 void rescale(bool hi){for(int i:{0,1}){static I temp[M+1];for(int j=0;j<=M;j++){
 int k=!j?0:hi?1+(j-1)*1000/s1:(j*1000+s0-1)/s0;temp[j]=k>M?0:v[i][k];}copy(temp,temp+M+1,v[i]);}}
};
Q a,b,lo,hi;
void save(int t){
 ofstream f("q"+to_string(t)+".txt");assert(f);
 for(int j=0;j<=M;j+=10)f<<j*1000000LL<<" "<<lo.v[0][j]<<" "<<lo.v[1][j]<<" "<<hi.v[0][j]<<" "<<hi.v[1][j]<<'\n';
}
void applymap(Tab& d,const Box& z,bool h,Q& q,int n,int cap,Q* base=nullptr){
 static int ix[2][M+1];static Q tmp;
 for(int i:{0,1}){
  int k=0,j=0;
  for(int t=0;t<=cap;t++){
   I x=t*1000000LL,m=h?max(z.k[0].high(i,x),z.k[1].high(i,x)):min(z.k[0].low(i,x),z.k[1].low(i,x))-z.m;
   I y=h?up(m-d.l[i].lo(m,k),1000000):(m-d.u[i].hi(m,k))/1000000;
   assert(y>=0);if(y>cap&&cap==M)assert(!q.v[i][t]);while(j<=min(y,I(cap)))ix[i][j++]=t;
  }while(j<=M)ix[i][j++]=M+1;
 }
 for(int r=0;r<n;r++){
  for(int j=0;j<=cap;j++){
   I x=ix[0][j]>M?0:q.v[0][ix[0][j]],y=ix[1][j]>M?0:q.v[1][ix[1][j]];
   tmp.v[0][j]=(9*x+y+9*h)/10;tmp.v[1][j]=(x+9*y+9*h)/10;
  }
  for(int i:{0,1})copy(tmp.v[i],tmp.v[i]+cap+1,q.v[i]);if(base)q.join(*base,h);
 }
}

int main(){
 setup();a.init(false,101000);b.init(true,101000);
 applymap(steady,Box(0,0),false,a,2300,101000);applymap(steady,Box(0,0),true,b,2300,101000);
 lo=a;hi=b;save(-1);a.rescale(false);b.rescale(true);
 for(int t=0;t<96;t++){
  if(t==95)p=37000000;
  if(t==0||t==4||t==8||t==16||t==32||t==64){lo=a;hi=b;}
  else {lo.join(a,false);hi.join(b,true);}
  for(int e:{0,4,8,16,32,64})if(t+1==(e==0?4:min(96,2*e)))save(e);
  applymap(T[t],price(t),false,a,1,M);applymap(T[t],price(t),true,b,1,M);
 }
 lo.init(false,M);hi.init(true,M);
 {
  applymap(T[96],price(96),false,lo,2300,M,&a);applymap(T[96],price(96),true,hi,2300,M,&b);
  lo.join(a,false);hi.join(b,true);
 }
 save(96);
}

