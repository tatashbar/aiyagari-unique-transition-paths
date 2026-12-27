#include "interval.h"
#include <iostream>
#include <string>
#include "env.h"
int main(){
 assert(fegetround()==FE_TONEAREST);
 band();tab[0].load(0);cout.precision(14);
 int z0=lround(s0*1000),z1=lround(s1*1000);
 double worst=0;
 for(int z=z0;z<z1;z+=10){
  ifstream in("q-1.txt");
  double l=z*.001,h=.001*min(z1,z+10);
  I w0=wage(l),w1=wage(h),charge=0;
  double prev[2]={};
  for(int j=0;j<=16000;j++){
   long long a,_,u[2];assert(in>>a>>_>>_>>u[0]>>u[1]);assert(a==10000000LL*j);
   I b(j*.01,(j+1)*.01);
   for(int i=0;i<=1;i++){
     if(j==16000){assert(!u[i]);continue;}
     if(!u[i])continue;
     I inc=I(.11734765,.11734771)*b+(.8+.4*i);
     I cash=.92*I(l,h)*b+I(w0.l,w1.u)*inc;
     I c=tab[0].at(i,cash);
     I A=.92*b+.36*w0/l*inc;
     I val=.75*pw(1+.041*(cash-c),3)*sq(A)/pw(c,4);
     if(val.u>prev[i]){
       charge=charge+(I(val.u)-prev[i])*I(u[i]/1e17);
       prev[i]=val.u;
     }
   }
  }
  cout<<"scale "<<z<<" through "<<min(z1,z+10)<<" fee "<<charge.u<<endl;
  worst=max(worst,charge.u);
 }
 cout<<"B "<<worst<<endl;
 for(int t:{0,4,8,16,32,64,96}){
  ifstream in("q"+to_string(t)+".txt");
  I fee=0,inc0=0,dec0=0;
  int k=max(1,t);
  for(int j=0;j<=16000;j++){
    long long a,l,h,u,v;assert(in>>a>>l>>h>>u>>v);assert(a==10000000LL*j);
    if(j==16000){assert(!u&&!v);continue;}
    double b=j*.01,x=(j+1)*.01;
    I inc=.14+.016*I(x)+.075*sq(max(0.,x-16))+.006*sq(max(0.,x-10));
    I dec=.14*max(0.,1-b/1.5);
    fee=fee+(inc-inc0)*I((u+v)/1e17)+(dec-dec0)*I((l+h)/1e17);
    inc0=inc;dec0=dec;
  }
  cout<<"epoch "<<t<<" cap "<<fee.u<<endl;
 }
}

