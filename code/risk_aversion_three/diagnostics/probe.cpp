#include "interval.h"
#include <string>
#include <iostream>
#include <array>
using namespace std;
constexpr int MX=160;
int db=100,nn=db*MX;
double m=.042,tau=1,base=.18,sl=.027,quad=.1;
I Rstar(1.03734765,1.03734771);
using Law=array<vector<double>,2>;
Law K,KK;
#include "env.h"
int nsplit=1;
double fcut=0,zcut=0;

struct Cell{
 I A,B,C,E,F,G,T,V;int j,l;
 bool corner;
 double ll,hh,p,scale;
  double value(double a,double b,bool check){
    if(corner)return B.l;
    double l=clamp(b/a,ll,hh);
    if(!check){
     double y=1-p+p*l*l*l;
     return bound(scale*((1-p)*b+p*l*l*l*l*a)/(y*cbrt(y)));
    }
    I ratio=I(b)/I(a);
    I z(clamp(ratio.l,ll,hh),clamp(ratio.u,ll,hh));
    I y=1-I(p)+I(p)*pw(z,3);
    double c=cbrt(y.u)+1e-10;assert(pw(c,3).l>y.u);
    I q=I(scale)*((1-I(p))*b+I(p)*pw(z,4)*a)/(y*c);
    return verify(q.l);
  }
  double bound(double P){
  double q=P*A.u,s=1/(1+q),d=T.l+(E.l*q+F.l)*s,h=T.u+(E.u*q+F.u)*s;
  if(V.u*s>=1)return -1;
  return (B.l*P-C.u)*s-G.u*max(d*d,h*h)/(1-V.u*s);
 }
 double verify(double P){
  I q=I(P)*A,s=1/(1+q);
  I d=T+(E*q+F)*s;
  if((1+q).l<=0||(V*s).u>=1)return -1;
  return ((B*P-C)*s-G*sq(d)/(1-V*s)).l;
 }
};
array<vector<Cell>,2>cells;
void prepare(int time,double w){
 slope=time>=95?.037:.027;auto& tt=tab[epoch(time)];
 int t=min(96,time+1);
 I w0=wage(lowerX[t]),w1=wage(upperX[t]),wn(w0.l,w1.u);
 I rn=.92+(Rstar-.92)*I((w1/upperX[t]).l,(w0/lowerX[t]).u);
 double scale=pow(.96*rn.u,-4./3)-1e-10;
 assert((pw(scale,3)*pw(.96*rn,4)).u<1);
 for(int g=0;g<nsplit;g++){
 double l=lowerX[time],d=upperX[time]-l;
 double x=l+d*g/nsplit-1e-11,y=l+d*(g+1)/nsplit+1e-11; if(time)cerr<<"price "<<time<<" "<<hexfloat<<x<<" "<<y<<defaultfloat<<" "<<nsplit<<endl;
 I wl=wage(x),wh=wage(y);
 I ww(wl.l,wh.u),r=.92+(Rstar-.92)*I((wh/y).l,(wl/x).u),f=.36*I((wh/y).l,(wl/x).u);
 I e=.64*(r-.92)/I(x,y),e0=.64*(Rstar-.92);
 for(int i=0;i<2;i++){
  I ell=.8+.4*i;
  for(int j=0;j<nn;j++){
   double b0=double(j)/db,b1=double(j+1)/db;
   I b(b0,b1);
   I cash=r*b+ell*ww;
   I c=tt.at(i,cash);
   I low=r*b0+ell*ww,high=r*b1+ell*ww;
   I gap=I(max(0.,((1-slope)*r-1).u))*(I(b1)-b0);
   I net((I(high.l)-tt.at(i,high.l)-I(b1)-gap).l,(I(low.u)-tt.at(i,low.u)-I(b0)+gap).u);
   I H=pw(1+m*b,3),U=pw(1+m*net/(1+m*b),3),M=f*ell-e*b;
   I W=3*H/sq(sq(c)),rr=sq(r),delta=U-.96;
   I cost=base+sl*I(b0)+quad*sq(max(b0-16.,0.))+.006*sq(max(0.,b0-10.))+zcut*max(0.,1-b1/1.5);
   I T=.32*c*(e-e0*tau*pw(c,3)/H);
   I V=cost/W-U*sq(M)/4;
   I a=cash-c; a.l=max(a.l,max((I(low.l)-tt.at(i,low.l)).l,(b+net).l)); a.u=min(a.u,min((I(high.u)-tt.at(i,high.u)).u,(b+net).u));
   int lo=max(0,int(a.l*db-1e-8)),hi=min(nn-1,max(0,int(a.u*db+1e-8)));
   lo=min(lo,nn-1);assert(lo<=hi);
   Cell &t=cells[i][j*nsplit+g];
   t.corner=cash.u<tt.d[i][0]-1e-10;
   t.A=1;t.B=.96*rr;t.C=rr*sq(delta)/(4*U);
   t.E=.96*r*M;t.F=0-r*M*delta/2;t.T=T;
   t.G=W/(4*cost);t.V=W*U*sq(M)/(4*cost);
   t.j=lo;t.l=hi;
   if(t.corner)t.B=rr*.96-W*sq(.96*r*M+T)/(4*cost);
   I ratio=tt.at(1,rn*a+wn*1.2)/tt.at(0,rn*a+wn*.8);
   t.ll=max(1.,ratio.l);t.hh=min(1.5,ratio.u);
   assert(t.ll<=t.hh);t.scale=scale;t.p=i?.1:.9;
  }
 }
 }
}
double step(int z,bool check=false){
 static double kbuf[2][66500];for(int i=0;i<2;i++)for(int j=0;j<nn;j++)kbuf[i][j]=.9*K[i][j]+.1*K[1-i][j];
 double worst=1,gap=2;int code=0;
 for(int i=0;i<2;i++)for(int j=0;j<nn;j++){
  double v=.25;
  for(int g=0;g<nsplit;g++){
   auto &t=cells[i][j*nsplit+g];
   double a=1,b=1;
   for(int k=t.j;k<=t.l;k++){a=min(a,K[0][k]);b=min(b,K[1][k]);}
   v=min(v,t.value(a,b,check));
  }
  gap=min(gap,v-K[i][j]);
  if(v<worst)code=(i+1)*1000000+j;
  worst=min(worst,v);
  KK[i][j]=v-2e-7;
 }
 if(z==-1||worst<0||z%500==0||gap>=0)cerr<<z<<" worst "<<worst<<" "<<code<<" gap "<<gap<<" "<<KK[0][200]<<" "<<KK[1][1800]<<" "<<KK[0][db*80]<<endl;
 if(worst<3e-7)exit(3);if(gap>1e-9&&z>=0)return 1;
 swap(KK,K);return worst;
}
int main(int argc,char**argv){
 assert(fegetround()==FE_TONEAREST);band();if(argc>=4){base=atof(argv[1]);sl=atof(argv[2]);quad=atof(argv[3]);}
 if(argc>=6){m=atof(argv[4]);tau=atof(argv[5]);}
 if(argc>=7){db=atoi(argv[6]);nn=MX*db;}
 double w=argc>7?atof(argv[7]):.0021;
 nsplit=argc>8?atoi(argv[8]):1;
 if(argc>9)fcut=atof(argv[9]);if(argc>10)zcut=atof(argv[10]); for(int i:{0,4,8,16,32,64,96})tab[i].load(i);
 for(int i=0;i<2;i++){cells[i].resize(nn*(nsplit+22));K[i].resize(nn,.12);KK[i]=K[i];}
 int nx=nsplit;nsplit=nx;prepare(96,w);
 for(int t=0;t<6500;t++){double val=step(t,t>=4000);if(val<0)return 1;if(val==1){if(t>=4000)break;t=3999;};if(t==6499)return 2;}
 cerr<<"stationary ok"<<endl;
 for(int t=95;t>=1;t--){nsplit=1+int((upperX[t]-lowerX[t])/.009);assert(nsplit<=nx+22);prepare(t,.0007+.016*decay93(t)+1e-7);double kmin=step(-t,true);if(t==1)assert(kmin>((s0<.9||s1>1.1)?-.049999:1e-6));}
 cerr<<"PASS "<<endl;
}

