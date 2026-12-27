#include "verify.cpp"
// Trial consumption bounds by backward graph construction with one-sided rounding.
V grid;
void prices(istream& f,int A){
 for(int j=0;j<T;j++){
   long long a;assert(f>>a&&abs(a)<185000000000LL);v[j]=a/1e12L;
 }
 v[T]=0;s=1+v[0];
 if(A){
  D a=A/100.L;
  assert(pwr(s-1e-12L,16)*pwr(a,25)<1-1e-14L&&pwr(s+1e-12L,16)*pwr(a,25)>1+1e-14L);
 }
 for(int j=0;j<=T;j++){
  D x=1+v[j],d=(A&&!j)?1.01e-12L:1e-16L;
  D w=powl(x,.36L),e=(A&&!j)?1e-12L:2e-14L;
  assert(pwr(w-e,25)<pwr(x-d,9)-1e-14L&&pwr(w+e,25)>pwr(x+d,9)+1e-14L);
  ww[j]={w-e,w+e};
  rr[j]={.92L+(Rl-.92L)*(w-e)/(x+d)-1e-16L,.92L+(Rh-.92L)*(w+e)/(x-d)+1e-16L};
  assert(rr[j].l>1.025L&&rr[j].h<1.053L&&ww[j].h<1.07L);
 }
}
void growth(){
 D p=1-sqrtl(.96L/Rl)-1e-12L,prod=max(s,1.L)+2e-12L;
 for(int j=T-1;j>=0;j--){
  D b=p*sqrtl(rr[j+1].l/.96L);
  p=b/(1+b)-1e-12L;
  assert(p>.02L);
  prod*=max(1.L,rr[j].h*(1-p))+1e-14L;
 }
 assert(prod<1.4L);
}
void generate(tab& p,const tab& q,bool up,double r,double w,double R){
 static V d[2],x[2],extra,inc;
 int n=q.x.size();
 double sign=up?1.:-1.;
 extra.clear();
 double inv=1./sqrt(.96*R);
 for(int i=0;i<2;i++){
  V& y=d[i];V& z=x[i];
  y.resize(n);z.resize(n);
  const V& a=q.c[i];const V& b=q.c[1-i];
  for(int j=0;j<n;j++)y[j]=inv/sqrt(.9/(a[j]*a[j])+.1/(b[j]*b[j]));
  double prev=0,ell=w*(.8+.4*i);
  for(int j=0;j<n;j++){
   double m=0;
   if(up&&j+1<n){
    double t=(a[j+1]-a[j])/a[j]-(b[j+1]-b[j])/b[j];
    m=.094*y[j+1]*t*t;
   }
   y[j]+=max(m,prev)+sign*1e-12;prev=m;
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
 assert(top>95.1);
 sort(extra.begin(),extra.end());
 p.x.clear();p.x.reserve(grid.size()+extra.size());
 int k=0;
 for(double b:grid){
  if(b>top)break;
  while(k<(int)extra.size()&&extra[k]<b){
   if(b-extra[k]>1e-6&&extra[k]-p.x.back()>1e-6)p.x.push_back(extra[k]);
   k++;
  }
  p.x.push_back(b);
 }
 int N=p.x.size();
 assert(p.x.back()>95.01);
 for(int i=0;i<2;i++){
  V& c=p.c[i];c.resize(N);
  const V& y=d[i];const V& z=x[i];
  int k=0;
  for(int h=0;h<N;h++){
   double a=p.x[h];
   while(z[k]<a)k++;
   c[h]=k?y[k]+(a-z[k])*(y[k]-y[k-1])/(z[k]-z[k-1]):r*a+w*(.8+.4*i);
  }
  if(up){
   inc.assign(N,0);k=1;
   for(int j=0;j<n&&z[j]<=p.x.back();j++)if(z[j]>=0){
    while(z[j]>p.x[k])k++;
    double u=y[j]-c[k]-(z[j]-p.x[k])*(c[k]-c[k-1])/(p.x[k]-p.x[k-1]);
    inc[k]=max(inc[k],u);inc[k-1]=max(inc[k-1],u);
   }
   for(int h=0;h<N;h++){
    c[h]=max(h?c[h-1]:0.,c[h]+inc[h]+2e-12);
    assert(h==0||c[h]-c[h-1]<2*(p.x[h]-p.x[h-1]));
   }
  }else for(int h=0;h<N;h++){
   c[h]-=2e-12;
   if(h)assert(c[h]>=c[h-1]&&c[h]-c[h-1]<2*(p.x[h]-p.x[h-1]));
  }
  assert(c.front()>.75&&c.back()<8);
 }
}
void run(bool upper){
 bool up=!upper;int sign=up?1:-1;
 tab tail=stat[upper?2:1];
 for(int i=0;i<2;i++)for(size_t j=0;j<tail.x.size();j++)
  tail.c[i][j]+=sign*(tail.x[j]*(Rh-Rl)+1e-13);
 for(int i=0;i<2;i++)for(size_t j=1;j<tail.x.size();j++)assert(tail.c[i][j]>=tail.c[i][j-1]);
 path.resize(T);
 for(int j=T-1;j>=0;j--){
  generate(path[j],j==T-1?tail:path[j+1],up,up?rr[j].h:rr[j].l,up?ww[j].h:ww[j].l,up?rr[j+1].l:rr[j+1].h);
 }
 Law l=base[upper];
 for(int j=0;j<T;j++){
  l=push(l,path[j],upper,upper?rr[j].h:rr[j].l,upper?ww[j].h:ww[j].l,j?1:s-sign*1.05e-12L);
  D z=(mean(l)-sign*(H+j+1)*2*step_error)*((upper?Rh:Rl)-.92L)/.5625L-1-v[j+1];
  errors[j]=max(errors[j],-z*sign+1e-11L);
 }
 trial[upper]=move(l);
}
int main(int argc,char**argv){
 static_assert(numeric_limits<double>::digits==53&&numeric_limits<D>::digits>=64);
 assert(fegetround()==FE_TONEAREST&&argc>=4);
 ifstream f("cache",ios::binary);
 auto get=[&](auto &z){int j;assert(f.read((char*)&j,sizeof j)&&j>0&&j<100000);z.resize(j);assert(f.read((char*)z.data(),sizeof(z[0])*j));};
 for(int u=0;u<=1;u++){
  auto& p=stat[u?2:1];get(p.x);get(p.c[0]);get(p.c[1]);
  for(int i=0;i<2;i++)get(base[u][i]);
 }
 int n=argc>5?atoi(argv[5]):11800,m=argc>6?atoi(argv[6]):13500;
 for(int j=0;j<=n;j++)grid.push_back(expm1(log(151.)*j/n));
 for(int j=0;j<=m;j++)mesh.push_back(expm1(log(121.)*j/m));
 for(auto z:{&mesh,&grid}){
  assert(z->front()==0&&z->back()<151);
  for(size_t j=1;j<z->size();j++)assert((*z)[j]>(*z)[j-1]+1e-6);
 }
 ifstream meshfile(argv[1]);int first=atoi(argv[2]),last=atoi(argv[3]);
 string line;
 for(int j=1;j<=last;j++){
  assert(getline(meshfile,line));if(j<first)continue;
  int A[]={105,95,110,90};istringstream row(line);prices(row,argc>=5&&atoi(argv[4])?A[j-1]:0);growth();fill(errors,errors+T,D(0));

  run(false);run(true);
  cout<<j<<" ";
  finish();
  cout.flush();
 }
}
