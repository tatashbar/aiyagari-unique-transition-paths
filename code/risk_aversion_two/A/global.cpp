#include "interval.h"
#include <string>
#include <iostream>
#include <array>
#include "env.h"
using LL=long long;
constexpr int n=160000;
LL l[2][n+2],u[2][n+2];
I R0(1.039011022,1.039011024),S=.5625/(R0-.92);
I r(double x){return .92+(R0-.92)*wage(x)/x;}
I ratio(Dtab& q, I a, I w,I R,int i,int j){
 I p=.9-.8*i;
 I low=q.at(0,R*a+.8*w),high=q.at(1,R*a+1.2*w);
 I l=high/low;
 if(!j){I m=l.u;return (1-p+p*m)/pwrt(1-p+p*m*m);}
 I m=max(l.l,1.),z=p*m*m;
 return (1-p+1.5*z)/((1-p+z)*pwrt(1+1.25*p));
}
struct Slab{I v,e,f,r,T[2];};
I fw(double x,double y){
 if(abs(y-x)<1e-4)return .36*I((wage(max(x,y))/max(x,y)).l,(wage(min(x,y))/min(x,y)).u);
 return (wage(y)-wage(x))/(I(y)-x);
}
I er(double x,double y){
 if(abs(y-x)<1e-4)return .64*(R0-.92)*I((wage(max(x,y))/sq(max(x,y))).l,(wage(min(x,y))/sq(min(x,y))).u);
 return (R0-.92)*(wage(x)/x-wage(y)/y)/(I(y)-x);
}
Slab make(double x,double X,double y,double Y){
 Slab v;
 I R=I(r(X).l,r(x).u);v.r=I(r(Y).l,r(y).u);
 v.v=I(y-X,Y-x);
 v.e=I(er(X,Y).l,er(x,y).u);
 v.f=I(fw(X,Y).l,fw(x,y).u);
 v.T[0]=v.r*pwrt(.96*R);v.T[1]=pwrt(v.r*R)*pwrt(.96*R);
 return v;
}
int run(int date,int step,int dv,int nx,int klim,int delta,int dtrend){
 ifstream fi("aim2/q"+to_string(date)+".txt");
 for(int k=0;k<=n;k+=10){
  LL a;fi>>a>>l[0][k]>>l[1][k]>>u[0][k]>>u[1][k];assert(fi&&a==1000000LL*k);
 }
 assert(u[1][n]==0&&u[0][n]==0);
 auto &tab0=tab[date];tab0.load(date);
 int end=date==0?4:min(2*date,64);
 double x0=lowerX[date],x1=upperX[date];
 I wnext(wage(x0).l,wage(x1).u),Rnext(r(x1).l,r(x0).u);
 I k(klim*1.e-6,(klim+delta*max(0,end-date-1))*1.e-6),dk=delta*1.e-6;
 int lowY=min(965,int(round(s0*1000))),highY=1229;
 I tau=.94;
 if(s0<.9){
  int lower=date==0?859:date==4?882:date==8?900:date==16?925:date==32?950:963;
  lowY=max(lowY,lower);if(!date)highY=1164;
  tau=!date?.92:date<32?.96:.94;
 }
 vector<int>bgrid;
 for(int j=0;j<n;j+=j<20000?step:(j<40000?step*2:step*5))bgrid.push_back(j);bgrid.push_back(n);
 int m=bgrid.size()-1;
 double maxfee=0;int ybad=0,xbad=0;
 for(int xix=0;xix<nx;xix++){
  double x=x0+(x1-x0)*xix/nx-1e-12,X=x0+(x1-x0)*(xix+1)/nx+1e-12;
  if(!xix)cout<<"epoch "<<date<<" "<<nx<<" "<<dv<<" "<<step<<endl;
  cout<<"x "<<hexfloat<<x<<" "<<X<<defaultfloat<<endl;
  I w(wage(x).l,wage(X).u),R(r(X).l,r(x).u);
  vector<Slab>sl;
  for(int j=lowY;j<highY;j+=dv){ double z=j*.001,h=min(j+dv,highY)*.001;
    z-=1e-12;h+=1e-12;if(!xix)cout<<"y "<<hexfloat<<z<<" "<<h<<defaultfloat<<endl;
    sl.push_back(make(x,X,z,h));}
  int count=sl.size();
  vector<vector<double>>cost(count,vector<double>(2*m));
  for(int i=0;i<2;i++)for(int ix=0;ix<m&&u[i][bgrid[ix]];ix++){
   I b(bgrid[ix]*.001,bgrid[ix+1]*.001),ell=.8+.4*i;
   I c=tab0.at(i,R*b+ell*w);
   I low=R*I(b.l)+ell*w,high=R*I(b.u)+ell*w;
   I gap=I(max(0.,((1-slope)*R-1).u))*(I(b.u)-b.l);
   I net((I(high.l)-tab0.at(i,high.l)-I(b.u)-gap).l,(I(low.u)-tab0.at(i,low.u)-I(b.l)+gap).u);
   I a=b+net;
   a.l=max(0.,a.l);
   I H=sq(1+(.041)* b),t=(.041)* net/(1+(.041)* b),diff=t*(2+t),U=1+diff;
   I V=1-tau*sq(c)/H,scale=2*H/(c*c*c*tau*S);
   for(int j=0;j<2;j++){
    double lb=1;for(int sub=0;sub<4;sub++){
       I seg=I(a.l)+(I(a.u)-I(a.l))*I(.25*sub,.25*(sub+1));
       lb=min(lb,ratio(tab0,seg,wnext,Rnext,i,j).l);
    }I p=lb;
    I J=U*p,K=(k+dk)*J,A=U+K;
    for(int y=0;y<count;y++){
     auto s=sl[y];I v=s.v,e=s.e,r=s.r;
     I M=s.f*ell-e*b;
     I B=0-r*(diff+2*K)+e*V*v*(.5+.5*j);
     I C=k*(J*sq(r)-s.T[j])+dk*J*sq(r);
     I D=0-(U+2*K)*M,E=2*K*r*M+e*c*V/2,F=K*sq(M);
     if(C.l<=0){cerr<<"C ";goto bad;}
     if(v.l>0){
      I q=b/v;I adj=E-B*D/(2*A)-2*(C-sq(B)/(4*A))*q;
      I pen=max(0.,adj.l);
      E=E-pen;F=F-pen*q;
     }
     {
      I az=(4*U*(k*(p*(sq(r)+r*e*V*v*(.5+.5*j)-k*s.T[j])-s.T[j])+dk*p*(sq(r)+r*e*V*v*(.5+.5*j)-k*s.T[j]))-sq(e*V*v*(.5+.5*j)-r*diff))/(4*C),dz=D-B*E/(2*C),fz=F-sq(E)/(4*C);
      I sig=1.5*v/c,bb=4*az-2*dz*sig,cc=sq(dz)-4*az*fz,det=16*az*(az-dz*sig+sq(sig)*fz);
      I factor=1;
      if(cc.u<=0&&az.l>0)continue;
      for(double theta:{.5,.25,.125,.0625}){
       if(bb.l>0&&det.l>0)break;
       factor=4*I(theta)/sq(1+I(theta));sig=(1+I(theta)/2)*v/c;
       bb=4*az-2*dz*sig;det=16*az*(az-dz*sig+sq(sig)*fz);
      }
      if(az.l<=0||bb.l<=0||det.l<=0){cerr<<"J "<<az.l<<" bb "<<bb.l<<" det "<<det.l<<" ";goto bad;}
      auto&z=cost[y][i*m+ix];
      if(cc.u>0)z=max(z,(scale*2*cc/((bb+pwrt(det))*e*factor)).u);
     }
     continue;
bad:cerr<<date<<" x "<<x<<" y "<<.001*(lowY+y*dv)<<" i "<<i<<" b "<<b.l<<" j "<<j<<" k "<<k.l<<" dk "<<dk.l<<endl;return 1;
    }
   }
  }
  for(int y=0;y<count;y++){
   I sum=0;
   for(int i=0;i<2;i++){
    LL rest=50000000000000000LL;
    int j=0,h=0;
    while(rest>0){
     while(l[i][bgrid[j+1]]>=rest)j++;
     while(u[i][bgrid[h+1]]>=rest)h++;
     LL val=max(l[i][bgrid[j+1]],u[i][bgrid[h+1]]);
     assert(j<=h&&h<m&&val<rest);
     double best=*max_element(cost[y].begin()+i*m+j,cost[y].begin()+i*m+h+1);
     sum=sum+I(best)*I((rest-val)/1.e17);
     rest=val;
    }
   }
   if(sum.u>maxfee){maxfee=sum.u;ybad=lowY+y*dv;xbad=xix;}
  }
 }
 cerr<<"date "<<date<<" max "<<maxfee<<" at "<<xbad<<" "<<ybad<<endl;
 return maxfee>=.99;
}
int main(){
 assert(fegetround()==FE_TONEAREST);band();
 int dates[]={0,4,8,16,32,64,64},standard[]={130,90,65,35,12,0},small[]={210,150,110,65,17,0},large[]={265,210,150,72,14,0};
 bool a=s0<.900,b=s1>1.1;
 int k=a?4300:b?3600:4800;
 for(int i=0;i<6;i++){
  int dk=(a?small:b?large:standard)[i];
  cout<<"K "<<k<<" "<<dk<<endl;
  if(run(dates[i],20,3,a?20:b?12:8,k,dk,0))return 1;
  k+=dk*(dates[i+1]-dates[i]);
 }
}
