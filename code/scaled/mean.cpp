// Bound expectations with exact monotone brackets for conditional quantiles.
#define main unused_compare_main
#include "compare.cpp"
#undef main
constexpr int pieces=20;
constexpr int top=nbin*pieces;
constexpr N probability=100000000000000000LL;
using Pair=array<vector<N>,2>;
Pair propagate(bool upperwealth,int steps){
 Pair prev,next; vector<array<int,2>> idx(top+1);
 for(int i=0;i<2;i++){
  prev[i].resize(top+2,upperwealth?0:probability);next[i].resize(top+2);
  prev[i][0]=0;prev[i][top+1]=probability;
  int end=-1,last=0;
  for(int j=0;j<=top;j++){
   N y=tab[int(upperwealth)].saving(i,j*(step/pieces),upperwealth);
   int ny=int((y+(upperwealth?step/pieces-1:0))/(step/pieces));
   if(ny<last||ny>top)abort();
   last=ny;
   for(;end<ny-1;)idx[++end][i]=j;
  }
  while(end<top)idx[++end][i]=top+1;
 }
 N add=upperwealth?0:9;
 for(int n=0;n<steps;n++){
  auto a=prev[0].data(),b=prev[1].data(),x=next[0].data(),y=next[1].data();
  for(int j=0;j<=top;j++){
   N l=a[idx[j][0]],r=b[idx[j][1]];
   x[j+1]=(9*l+r+add)/10;
   y[j+1]=(l+9*r+add)/10;
  }
  prev.swap(next);
 }
 for(int i=0;i<2;i++)if(prev[i][0]||prev[i].back()!=probability||!is_sorted(prev[i].begin(),prev[i].end()))abort();
 return prev;
}
using Row=array<N,10>;
Row mergeRow(Row a,const Row& b){
 for(int j=0;j<10;j++)a[j]=max(a[j],b[j]);
 return a;
}
int main(int argc,char**argv){
 if(argc<4){cerr<<"usage: ./mean stationary_dir iterations table [more_tables]\n";return 2;}
 tab[0].load(string(argv[1])+"/R104044.txt",false);
 tab[1].load(string(argv[1])+"/R104049.txt",true);
 int steps=stoi(argv[2]);
 Pair lo=propagate(false,steps),hi=propagate(true,steps);
 for(int arg=3;arg<argc;arg++){
  vector<Row> cells(nbin);
  ifstream tabfile(argv[arg]);
  for(auto& row:cells){
   for(auto& c:row)if(!(tabfile>>c))abort();
   row[2]=-row[2];row[3]=-row[3];
  }
  Row extra;
  for(auto& c:extra)if(!(tabfile>>c))abort();
  extra[2]=-extra[2];extra[3]=-extra[3];
  cells[0]=mergeRow(cells[0],extra);
  vector<vector<Row>> tree{cells};
  for(int i=1;2*i<=nbin;i*=2){
   const auto& old=tree.back();vector<Row> next(nbin+1-2*i);
   for(int j=0;j<int(next.size());j++)next[j]=mergeRow(old[j],old[j+i]);
   tree.push_back(move(next));
  }
  array<W,5> mass={};
  for(int i=0;i<2;i++){
   int l=0,u=0;
   for(N z=0;z<probability;){
    while(lo[i][l+1]<=z)l++;
    while(hi[i][u+1]<=z)u++;
    if(l>u||u>top)abort();
    int a=min(nbin-1,l/pieces),b=min(nbin-1,u/pieces);
    int power=31-__builtin_clz(b-a+1);
    Row maxima=mergeRow(tree[power][a],tree[power][b+1-(1<<power)]);
    N y=min(lo[i][l+1],hi[i][u+1]);
    for(int t=0;t<5;t++)mass[t]+=W(y-z)*maxima[2*t+i];
    z=y;
   }
  }
  cout<<"PASS B quantile means, "<<argv[arg]<<" f0 f1lo f1hi f2 init (1e-12 units):";
  for(int t=0;t<5;t++)cout<<' '<<(t==1?-1:1)*ceilq(mass[t],2*probability);
  cout<<'\n';
 }
}
