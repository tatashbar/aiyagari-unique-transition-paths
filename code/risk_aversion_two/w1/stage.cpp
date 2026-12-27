#include "verify.cpp"
int main(){
 static_assert(numeric_limits<double>::digits==53&&numeric_limits<D>::digits>=64);
 assert(fegetround()==FE_TONEAREST);
 int n=52000;
 for(int j=0;j<=n;j++){
   double x=expm1(log(121.)*j/n);
   assert((j==0?x==0:x>mesh.back()+1e-6)&&x<120.01);
   mesh.push_back(x);
 }
 propose(verify_all,-1);
 ofstream f("cache",ios::binary);
 auto put=[&](const auto &z){int j=z.size();f.write((const char*)&j,sizeof j);f.write((const char*)z.data(),sizeof(z[0])*z.size());};
 for(int u=0;u<=1;u++){
  auto& p=stat[u?2:1];put(p.x);put(p.c[0]);put(p.c[1]);
  for(int i=0;i<2;i++)put(base[u][i]);
 }
 assert(f);
}
