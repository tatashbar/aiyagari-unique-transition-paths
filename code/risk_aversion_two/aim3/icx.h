// Increasing-convex order bounds. Prefixes are rounded up in the lower
// projection, down in the upper. This preserves label masses exactly.
using AP=array<I,2>;
using APZ=array<Z,2>;
constexpr I mass=100000000000000000LL;
constexpr I split=(I(1)<<60);
constexpr I floorR=92*P/100;
struct Bucket{AP m;APZ w;};
vector<I> grid;
int support;
void setup(int scale){
    I x=0;
    for(int a:{110,140}) {
        while(x<P*a){
            grid.push_back(x);
            x=min(a*P,x+(P+x)/scale);
        }
        if(a==110)support=grid.size();
    }
    grid.push_back(x);
}
struct Law{
    vector<AP> m,x;
    Law():m(grid.size()),x(grid.size()){}
    void initial(bool upper){
        int i=upper?support:0;
        m[i]={mass,mass};x[i]={grid[i],grid[i]};
    }
    Z mean()const{
        Z s=0;
        for(size_t j=0;j<m.size();j++)for(int i=0;i<2;i++)s+=Z(x[j][i])*m[j][i];
        return s;
    }
};
struct MapEntry{int k;I p;};
struct Engine{
    bool upper;
    vector<Bucket> out;
    vector<array<MapEntry,2>> map;
    Engine(bool u):upper(u),out(grid.size()),map(grid.size()){}
    void step(Law& law,const Data& d,I r,I w,bool init=false,bool cached=false){
        fill(out.begin(),out.end(),Bucket{});
        for(int i=0;i<2;i++){
            int k=0,j=0;
            for(int n=0;n<(int)grid.size();n++){
                I mass0=law.m[n][i];
                if(!mass0&&!(init&&upper&&n<=support))continue;
                I y=0,p=0;
                if(cached&&upper){
                    k=map[n][i].k;p=map[n][i].p;
                }else{
                    I x=init&&upper?grid[n]:law.x[n][i];
                    assert(x>=0&&x<=d.back()[0]);
                    while(d[j+1][0]<x)++j;
                    auto& a=d[j];auto& b=d[j+1];
                    I c=lin(a[0],b[0],a[i+1],b[i+1],x,!upper);
                    y=max(I(0),cash(x,i,r,w,upper)-c);
                    assert(y<=(init||cached?110:140)*P);
                    while(k&&grid[k]>y)--k;
                    while(grid[k+1]<y)++k;
                    if(upper){
                        p=over(Z(y-grid[k])*split,grid[k+1]-grid[k],true);
                        if(init)map[n][i]={k,p};
                    }
                }
                if(upper){
                    I high=(Z(mass0)*p+split-1)>>60;
                    out[k].m[i]+=mass0-high;
                    out[k+1].m[i]+=high;
                }else{
                    out[k].m[i]+=mass0;
                    out[k].w[i]+=Z(y)*mass0;
                }
            }
        }
        AP rem{upper?0:9,upper?0:9},tot{0,0};
        for(int n=0;n<(int)grid.size();n++){
            auto& b=out[n];
            if(!(b.m[0]|b.m[1])){law.m[n]={0,0};continue;}
            for(int i=0;i<2;i++){
                I den=9*b.m[i]+b.m[1-i],a=den+rem[i];
                law.m[n][i]=a/10;
                rem[i]=a%10;
                tot[i]+=a/10;
                law.x[n][i]=upper?grid[n]:(9*b.w[i]+b.w[1-i])/den;
            }
        }
        assert(tot[0]==mass&&tot[1]==mass);
    }
};
Law stat[2][2];
string reports[4];
void invariant(int id,int reps){
    bool up=id%2==0;
    int h=id/2;
    auto& u=stat[h][up];
    u=Law();u.initial(up);
    Engine E(up);
    for(int k=0;k<reps;k++)E.step(u,stationary[id],h?RH:RL,P,k==0,k>0);
    Z sum=u.mean();
    I a=sum/(2*mass),b=over(sum,2*mass,true);
    I r=(h?RH:RL)-floorR;
    I target=Z(P)*P*9/(16*r);
    reports[id]="stationary "+to_string(id)+" interval "+to_string(a)+" "+to_string(b)+" target floor "+to_string(target);
    if(id==0)assert(b<target);
    if(id==3)assert(a>target+1);
}
vector<AP> residual;
I loss(const Law& hi,const Law& lo) {
    // Difference of stop losses is piecewise affine. Sweep the union
    // of support points from right to left, testing the breakpoints and 0.
    Z total=0;
    for(int i=0;i<2;i++){
        int j=grid.size()-1,k=j;
        I m=0;
        Z s=0,best=0;
        while(true){
            while(j>=0&&!hi.m[j][i])--j;
            while(k>=0&&!lo.m[k][i])--k;
            I x=max(j<0?0:hi.x[j][i],k<0?0:lo.x[k][i]);
            best=max(best,s-Z(m)*x);
            if(!x)break;
            if(j>=0&&hi.x[j][i]==x){m+=hi.m[j][i];s+=Z(x)*hi.m[j][i];--j;}
            if(k>=0&&lo.x[k][i]==x){m-=lo.m[k][i];s-=Z(x)*lo.m[k][i];--k;}
        }
        total+=best;
    }
    return over(total,2*mass,true);
}
I gap[2];
void path(bool upper){
    Law u=stat[upper][upper];
    Engine E(upper);
    for(size_t j=0;j<grid.size();j++)for(int i=0;i<2;i++)
        u.x[j][i]=over(Z(u.x[j][i])*prices[0].x[upper],P,upper);
    for(int t=0;t<T;t++){
        E.step(u,trial[t],prices[t].r[upper],prices[t].w[upper]);
        I a=over(u.mean(),2*mass,upper);
        I z=over(Z(16)*a*((upper?RH:RL)-floorR),9*P,upper);
        residual[t+1][upper]=z-prices[t+1].x[!upper];
    }
    gap[upper]=upper?loss(u,stat[0][0]):loss(stat[1][1],u);
    cout<<"stop loss ceiling "<<upper<<" "<<gap[upper]<<endl;
}
void finish(){
    // q^2=beta*R for fixed prices. Bound the tail from T+1.
    I r=RH-floorR;
    assert(Z(16)*r*(16*r)*25*25 < Z(22*22)*9*9*P*(25*P-24*RH));
    I tail=over(Z(22)*max(gap[0],gap[1]),5,true);
    Z total=Z(tail)*tail;
    for(int t=1;t<=T;t++){
        auto a=residual[t];
        assert(a[0]<=a[1]&&max(abs(a[0]),abs(a[1]))<P/1000);
        total+=max(Z(a[0])*a[0],Z(a[1])*a[1]);
    }
    I low=0,high=P;
    while(high-low>1){
        I k=(high+low)/2;
        if(Z(k)*k<total)low=k;
        else high=k;
    }
    cout<<"ell2 residual bound in 1e-16 units "<<high<<endl;
    assert(total<=Z(high)*high&&high<=43*(P/1000000));
}
