#define CHECK_TRIAL
#include "common.hpp"
struct Bounds {D l,h;};
V grid;
Bounds rr[T+1],ww[T+1];D v[T+1],s,errors[T];Law trial[2];
D power(D x,int k){D u=1;while(k){if(k%2)u*=x;x*=x;k/=2;}return u;}
void prices(istream& f,int A){
 for(int j=0;j<T;j++){long long a;assert(f>>a&&abs(a)<185000000000LL);v[j]=a/1e12L;}
 v[T]=0;s=1+v[0];
 if(A){
  D a=A/100.L;
  assert(power(s-1e-12L,16)*power(a,25)<1-1e-14L&&power(s+1e-12L,16)*power(a,25)>1+1e-14L);
 }
 for(int j=0;j<=T;j++){
  D x=1+v[j],d=(A&&!j)?1.01e-12L:1e-16L;
  D w=powl(x,.36L),e=(A&&!j)?1e-12L:2e-14L;
  assert(power(w-e,25)<power(x-d,9)-1e-14L&&power(w+e,25)>power(x+d,9)+1e-14L);
  ww[j]={w-e,w+e};
  rr[j]={.92L+(Rl-.92L)*(w-e)/(x+d)-1e-16L,.92L+(Rh-.92L)*(w+e)/(x-d)+1e-16L};
  assert(rr[j].l>1.02L&&rr[j].h<1.055L&&ww[j].h<1.07L);
 }
 D prod=max(s,1.L)*scale+2e-12L,p=.037L;
 assert(power(1-p,3)*Rl*Rl>.96L);
 for(int j=T-1;j>=0;j--){
   D r=rr[j+1].l,g=cbrtl(r*r/.96L)-1e-13L;
   assert(g>1&&power(g,3)*.96L<r*r-1e-15L);
   p=p*g/(1+p*g)-1e-13L;
   prod*=max(1.L,rr[j].h*(1-p))+1e-14L;
 }
 assert(prod<1.5L);cerr<<"growth "<<prod<<"\n";
}
void run(bool upper){
 bool up=!upper;int sign=up?1:-1;
 Pol tail=stat[upper?2:1];
 for(size_t j=0;j<tail.x.size();j++){
   double x=tail.x[j]*(up?1/scale:scale);tail.x[j]=x;
   for(int i=0;i<2;i++){
    tail.c[i][j]+=sign*((x+3.6)*(Rh-Rl)+1e-12);
    if(j)assert(tail.c[i][j]>=tail.c[i][j-1]);
   }
 }
 while(tail.x.back()>99.99){
  tail.x.pop_back();for(int i:{0,1})tail.c[i].pop_back();
 }
 static vector<Pol> path(T);
 for(int j=T-1;j>=0;j--){
  step(path[j],j==T-1?tail:path[j+1],up,up?rr[j].h:rr[j].l,up?ww[j].h:ww[j].l,up?rr[j+1].l:rr[j+1].h,grid,1e-12);
 }
 Law l=base[upper];D zeta=upper?scale:1/scale;
 for(int j=0;j<T;j++){
  l=push(l,path[j],upper,upper?rr[j].h:rr[j].l,upper?ww[j].h:ww[j].l,j?1:s*zeta-sign*1.1e-12L);
  D z=(mean(l)-sign*(H+j+1)*2*eps)*((upper?Rh:Rl)-.92L)/.5625L-1-v[j+1];
  errors[j]=max(errors[j],-z*sign+1e-11L);
 }
 trial[upper]=move(l);
}
D call(const Law&a,const Law&b){
 D ans=0;
 for(int i=0;i<2;i++){
  int j=a[i].size()-1,k=b[i].size()-1;D m=0,c=0,d=0;
  while(j>=0||k>=0){
   bool left=k<0||(j>=0&&a[i][j].x>b[i][k].x);auto z=left?a[i][j--]:b[i][k--];
   D p=left?z.m:-z.m;m+=p;c+=p*D(z.x);d=max(d,c-z.x*m);
  }
  ans+=max(c,d);
 }
 return ans;
}
void finish(){
 Law lo=base[0],hi=base[1];
 for(int i:{0,1}){
  for(auto& z:lo[i])z.x/=scale;
  for(auto& z:hi[i])z.x*=scale;
 }
 D diff=max(call(trial[1],lo),call(hi,trial[0]))+(2*H+T)*2*eps+1e-10L;
 D er=inner_product(errors,errors+T,errors,D(0));
 assert(.96L*Rh<power(.99862L,3)&&power(4.2L*.5625L/(Rh-.92L),2)*(1-.99862L*.99862L)>1);
 D result=sqrtl(er+4.2L*4.2L*diff*diff);
 cout<<setprecision(10)<<"finite norm "<<sqrtl(er)<<" call gap "<<diff<<" total "<<result<<"\n"<<flush;
 assert(result<.00029999L);
}
int main(int argc,char**argv){
 env();assert(argc>=5);
 ifstream f("../cache",ios::binary);
 auto get=[&](auto &z){int j;assert(f.read((char*)&j,sizeof j)&&j>0&&j<100000);z.resize(j);assert(f.read((char*)z.data(),sizeof(z[0])*j));};
 for(int u=0;u<=1;u++){
  auto& p=stat[u?2:1];get(p.x);get(p.c[0]);get(p.c[1]);
  for(int i=0;i<2;i++)get(base[u][i]);
 }
 int n=argc>5?atoi(argv[5]):14500,m=argc>6?atoi(argv[6]):17000;
 for(int j=0;j<=n;j++)grid.push_back(expm1(log(101.)*j/n));
 meshgrid(m);
 for(size_t j=1;j<grid.size();j++)assert(grid[j]>grid[j-1]+1e-6);
 ifstream meshfile(argv[1]);int first=atoi(argv[2]),last=atoi(argv[3]);string line;
 for(int j=1;j<=last;j++){
  assert(getline(meshfile,line));if(j<first)continue;
  int A[]={110,90,105,95,102,98};assert(j>=1&&j<=6);istringstream row(line);prices(row,A[j-1]);fill(errors,errors+T,D(0));
  run(false);run(true);cout<<j<<" ";finish();
 }
}
