#include "params.h"
struct Dtab{
 vector<double>d[4],m[4];
 void load(int t){
  ifstream f("aim2/d"+to_string(t)+".txt");long long a,b;
  assert(f);
  while(f>>a)for(int k=0;k<4;k++){
    f>>b;assert(f);d[k].push_back(b/1e9);m[k].push_back((a+b)/1e9);
  }
 }
 double low(int i,double x){
  int j=lower_bound(m[i].begin(),m[i].end(),x)-m[i].begin();
  if(!j)return x-1e-9;
  if(j==int(m[i].size()))return d[i].back()+slope*(x-m[i].back())-1e-9;
  return x-j*.005+.005*(m[i][j]-x)/(m[i][j]-m[i][j-1])-1e-9;
 }
 double high(int i,double x){
  i+=2;
  int j=upper_bound(m[i].begin(),m[i].end(),x)-m[i].begin();
  if(!j)return x+1e-9;
  double a=(j-1)*.005;
  if(j<int(m[i].size())) a=max(a,.005*j-(1-slope)*(m[i][j]-x));
  return x-a+1e-9;
 }
 I at(int i,I cash){return I(low(i,cash.l),high(i,cash.u));}
};
Dtab tab[97];
int epoch(int t){for(int a:{96,64,32,16,8,4,0})if(t>=a)return a;abort();}
