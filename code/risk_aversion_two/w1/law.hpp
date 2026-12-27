constexpr D step_error=4e-11L;
constexpr int H=5300;
struct pt{double x,m;};
using Law=array<vector<pt>,2>;
V mesh;
D mean(const Law& L){D t=0;for(auto &p:L)for(auto z:p)t+=D(z.x)*z.m;return t;}
Law push(const Law& law,const tab& rule,bool upper,double r,double w,double scale=1){
 static vector<D> mass[2],mom[2];
 static vector<unsigned> count[2];
 int n=mesh.size();
 Law out;
 for(int i=0;i<2;i++){
  int k=1,j=1;
  mass[i].assign(n,0);mom[i].assign(n,0);count[i].assign(n,0);
  D ps=0;
  for(auto z:law[i]){
   double x=z.x*scale;assert(x<=rule.x.back());
   while(x>rule.x[k])k++;
   assert(x>=rule.x[k-1]);
   double c=rule.c[i][k]+(x-rule.x[k])*(rule.c[i][k]-rule.c[i][k-1])/(rule.x[k]-rule.x[k-1]);
   double b=max(0.,r*x+w*(.8+.4*i)-c);
   while(j<n&&b>mesh[j])j++;
   assert(j<n);
   while(j>1&&b<mesh[j-1])j--;
   assert(z.m>=1e-30);ps+=z.m;
   if(upper){
    double f=(b-mesh[j-1])/(mesh[j]-mesh[j-1]);
    assert(0<=f&&f<=1);
    mass[i][j-1]+=z.m*(1-f);mass[i][j]+=z.m*f;
    count[i][j-1]++;count[i][j]++;
   }else{
    int t=j-(2*b<mesh[j]+mesh[j-1]);
    mass[i][t]+=z.m;mom[i][t]+=z.m*b;
    count[i][t]++;
   }
  }
  assert(ps<.51L);
 }
 for(int i=0;i<2;i++){
  out[i].reserve(n);
  for(int j=0;j<n;j++){
   assert(count[i][j]<10000);
   D m=.9L*mass[i][j]+.1L*mass[1-i][j];
   if(m>1e-29L){
    double x=upper?mesh[j]:double((.9L*mom[i][j]+.1L*mom[1-i][j])/m);
    out[i].push_back({x,double(m)});
   }
  }
 }
 return out;
}
D call(const Law&a,const Law&b){
 D ans=0;
 for(int i=0;i<2;i++){
  int j=a[i].size()-1,k=b[i].size()-1;
  D m=0,c=0,d=0;
  while(j>=0||k>=0){
   bool left=k<0||(j>=0&&a[i][j].x>b[i][k].x);auto z=left?a[i][j--]:b[i][k--];
   double p=left?z.m:-z.m;
   m+=p;c+=p*D(z.x);d=max(d,c-z.x*m);
  }
  ans+=max(c,d);
 }
 return ans;
}
D errors[T];
Law base[2],trial[2];
void station(int id){
 bool upper=!(id%2);D r=id<2?Rl:Rh;
 Law l;
 for(int i=0;i<2;i++)l[i].push_back({upper?110.:0.,.5});
 for(int j=1;j<=H;j++)l=push(l,stat[id],upper,r,1.);
 D gap=mean(l)-.5625L/(r-.92L);
 cerr<<"station "<<id<<" gap "<<setprecision(12)<<gap<<"\n";
 if(id==0)assert(gap<-H*step_error);
 if(id==3)assert(gap>H*step_error);
 if(id==1||id==2)base[upper]=move(l);
}
vector<tab> path;
void forward(bool upper){
 D r=upper?Rh:Rl;int sign=upper?1:-1;Law l=base[upper];
 for(int j=0;j<T;j++){
  l=push(l,path.back(),upper,upper?rr[j].h:rr[j].l,upper?ww[j].h:ww[j].l,j?1:s+sign*1.1e-12L);
  path.pop_back();
  D z=(mean(l)+sign*(H+j+1)*step_error)*(r-.92L)/.5625L-1-v[j+1];
  errors[j]=max(errors[j],z*sign+1e-11L);
 }
 trial[upper]=move(l);
}
void finish(){
 D diff=max(call(trial[1],base[0]),call(base[1],trial[0]))+(2*H+T)*2*step_error+1e-10L;
 D er=inner_product(errors,errors+T,errors,D(0));
 D result=sqrtl(er+4.4L*4.4L*diff*diff);
 cout<<setprecision(10)<<"finite norm "<<sqrtl(er)<<" call gap "<<diff<<" total "<<result<<"\n";
 assert(result<.00022999L);
}
