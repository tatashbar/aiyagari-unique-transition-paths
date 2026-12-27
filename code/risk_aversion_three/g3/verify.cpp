// Independent gamma-three checker. No numerical routines are imported
// from the proposal generator. Compile with -ffp-contract=off -static.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using Z=__int128_t;
using Knot=array<I,3>;
using Data=vector<Knot>;
constexpr I P=1000000000000000LL;
constexpr I mass=100000000000000000LL;
constexpr I dep=92*P/100;
I RL,RH;
Data raw[4];
void proposals();
int countBlocks=0;
I divup(Z a,I b,bool h){
    assert(b>0&&a>=0);
    return (a+(h?b-1:0))/b;
}
I lin(I x,I y,I a,I b,I t,bool hi){
    assert(x<=t&&t<=y&&a>=0&&b>=0);
    return divup(Z(t-x)*b+Z(y-t)*a,y-x,hi);
}
I cash(I x,int i,I r,bool hi){
    return divup(Z(x)*r,P,hi)+(4+2*i)*P/5;
}
struct Trio{I c,l,h;};
void polynomial(Trio a,Trio b,int i,I rate,bool upper){
    // Bernstein coefficients of beta*r*c^3*(p H^3+(1-p)L^3)-L^3 H^3.
    // The three affine factors have already been bounded in opposite
    // directions at the endpoints according to the desired Euler sign.
    int weight=i?1:9;
    const I z=divup(Z(24)*rate,25,!upper);
    I C[4],L[4],H[4],B[4];
    int bin[]={1,3,3,1};
    for(int j=0;j<4;j++){
        auto cube=[&](I x,I y,bool side){
            I l=divup(Z(j>=1?y:x)*(j>=2?y:x),P,side);
            return divup(Z(l)*(j==3?y:x),P,side);
        };
        C[j]=cube(a.c,b.c,!upper);
        L[j]=cube(a.l,b.l,upper);
        H[j]=cube(a.h,b.h,upper);
        I ll=cube(a.l,b.l,!upper),hh=cube(a.h,b.h,!upper);
        B[j]=divup(Z(z)*(Z(weight)*hh+Z(10-weight)*ll),10*P,!upper);
    }
    Z c[7]={};
    for(int j=0;j<=3;j++)for(int k=0;k<=3;k++)
        c[j+k]+=bin[j]*bin[k]*(Z(C[j])*B[k]-Z(L[j])*H[k]);
    for(Z w:c)if(upper?w<0:w>0){
        cerr<<"Euler failed "<<i<<" "<<upper<<" "<<a.c<<" "<<b.c<<" "<<a.l<<" "<<a.h<<" "<<rate<<endl;
        abort();
    }
}
void verify(const Data& d,int i,I rate,bool upper){
    size_t j=1;
    I prev=0,pc=0;
    for(size_t k=0;k<d.size();k++){
        I c=d[k][i+1],s=cash(d[k][0],i,rate,upper)-c;
        if(!upper&&s<0){cerr<<"s<0 "<<s<<" "<<k<<endl;abort();}
        if(k&&max(prev,s)>=0){
            I lo=min(prev,s),hi=max(prev,s),l=prev<=s?pc:c,h=prev<=s?c:pc;
            assert(hi<=d.back()[0]);
            I x=max(lo,I(0));
            while(j>1&&d[j-1][0]>x)--j;
            while(d[j][0]<x)++j;
            auto point=[&](I z,I v){
                auto p=d[j-1],q=d[j];
                return Trio{v,lin(p[0],q[0],p[1],q[1],z,upper),lin(p[0],q[0],p[2],q[2],z,upper)};
            };
            Trio f=point(x,x==lo?l:lin(lo,hi,l,h,x,!upper));
            while(d[j][0]<hi){
                I y=d[j][0];
                Trio g{lin(lo,hi,l,h,y,!upper),d[j][1],d[j][2]};
                if(y>x)polynomial(f,g,i,rate,upper);
                f=g;x=y;++j;
            }
            polynomial(f,point(hi,h),i,rate,upper);
        }
        prev=s;pc=c;
    }
}
void receive(int id,const Data& src){
    assert(id>=0&&id<4&&raw[id].empty());countBlocks++;
    Data& d=raw[id];d=src;
    assert(d.size()>1&&d[0][0]==0);
    for(size_t k=0;k<d.size();k++){
        auto& p=d[k];
        assert(p[0]>=0&&p[0]<=P);
        for(int j=1;j<=2;j++)assert(p[j]>0&&p[j]<8*P/100);
        for(auto& v:p)v*=100;
        if(k){
            assert(p[0]>d[k-1][0]);
            for(int j=1;j<=2;j++)assert(p[j]>=d[k-1][j]&&p[j]-d[k-1][j]<=2*(p[0]-d[k-1][0]));
        }
    }
    assert(d.back()[0]==100*P);
    for(int i=0;i<2;i++)verify(d,i,id>=2?RH:RL,id%2);
    cout<<"stationary policy "<<id<<" knots "<<d.size()<<endl;
}
using AP=array<I,2>;
using APZ=array<Z,2>;
constexpr I split=I(1)<<60;
struct Bucket{AP m;APZ w;};
vector<I> fixedgrid;
void grid_init(int scale){
    for(I x=0;x<100*P;x+=(P+x)/scale)fixedgrid.push_back(x);
    fixedgrid.push_back(100*P);
}
struct Law{
    vector<AP> m,x;
    Law():m(fixedgrid.size()),x(fixedgrid.size()){}
    void initial(bool upper){
        int j=upper?fixedgrid.size()-1:0;
        m[j]={mass,mass};x[j]={fixedgrid[j],fixedgrid[j]};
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
    Engine(bool u):upper(u),out(fixedgrid.size()),map(fixedgrid.size()){}
    void step(Law& law,const Data& d,I r,bool init){
        fill(out.begin(),out.end(),Bucket{});
        for(int i=0;i<2;i++){
            int k=0,j=0;
            for(int n=0;n<(int)fixedgrid.size();n++){
                I mass0=law.m[n][i];
                if(!mass0&&!(init&&upper))continue;
                I y=0,p=0;
                if(!init&&upper){
                    k=map[n][i].k;p=map[n][i].p;
                }else{
                    I x=init&&upper?fixedgrid[n]:law.x[n][i];
                    assert(x>=0&&x<=d.back()[0]);
                    while(d[j+1][0]<x)++j;
                    auto& a=d[j];auto& b=d[j+1];
                    I c=lin(a[0],b[0],a[i+1],b[i+1],x,!upper);
                    y=max(I(0),cash(x,i,r,upper)-c);
                    assert(y<=100*P);
                    while(k&&fixedgrid[k]>y)--k;
                    while(fixedgrid[k+1]<y)++k;
                    if(upper){
                        p=divup(Z(y-fixedgrid[k])*split,fixedgrid[k+1]-fixedgrid[k],true);
                        map[n][i]={k,p};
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
        for(int n=0;n<(int)fixedgrid.size();n++){
            auto& b=out[n];
            if(!(b.m[0]|b.m[1])){law.m[n]={0,0};continue;}
            for(int i=0;i<2;i++){
                I den=9*b.m[i]+b.m[1-i],a=den+rem[i];
                law.m[n][i]=a/10;
                rem[i]=a%10;
                tot[i]+=a/10;
                law.x[n][i]=upper?fixedgrid[n]:(9*b.w[i]+b.w[1-i])/den;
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
    for(int k=0;k<reps;k++)E.step(u,raw[id],h?RH:RL,k==0);
    Z sum=u.mean();
    I a=sum/(2*mass),b=divup(sum,2*mass,true);
    I r=(h?RH:RL)-dep;
    I target=Z(P)*P*9/(16*r);
    reports[id]="stationary "+to_string(id)+" interval "+to_string(a)+" "+to_string(b)+" target floor "+to_string(target);
    cerr<<reports[id]<<endl;
}
void icx(int scale,int reps){
    grid_init(scale);
    thread workers[4];
    for(int i=0;i<4;i++)workers[i]=thread(invariant,i,reps);
    for(auto& t:workers)t.join();
    for(auto& r:reports)cout<<r<<endl;
    assert(divup(stat[0][1].mean(),2*mass,true)<Z(P)*P*9/(16*(RL-dep)));
    assert(divup(stat[1][0].mean(),2*mass,false)>Z(P)*P*9/(16*(RH-dep))+1);
    I m=P+3*(RH-RL);
    for(int u=0;u<2;u++)
        for(auto& b:stat[u][u].x)for(auto& x:b)
            x=u?divup(Z(x)*m,P,true):divup(Z(x)*P,m,false);
}
void stationary(){
    RL=1037347675200000LL; RH=1037347678000000LL;
    proposals();assert(countBlocks==4);
    icx(13500,5700);
}
#ifdef STATION
int main(){stationary();}
#endif
#ifndef STATION
#include "trial.h"
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559);
    vector<vector<I>> mesh;
    ifstream f(argv[1]);
    I x;while(f>>x){
        vector<I> v(check::T);v[0]=x;for(int i=1;i<check::T;i++)f>>v[i];
        assert(f);mesh.push_back(v);
    }
    assert(mesh.size());
    stationary();
    int jobs=argc>2?stoi(argv[2]):3;
    assert(1<=jobs&&jobs<=6);
    int n=argc>3?stoi(argv[3]):18000;
    assert(n>=5000&&n<=30000);
    check::init(n);
    vector<int> ix;
    for(int k=4;k<argc;k++)ix.push_back(stoi(argv[k]));
    if(ix.empty())for(int j=0;j<(int)mesh.size();j++)ix.push_back(j);
    atomic<size_t> next{0};
    vector<I> results(ix.size());
    mutex gate;
    auto run=[&](){
        while(true){
            auto k=next.fetch_add(1);
            if(k>=ix.size())return;
            auto z=check::verify(mesh.at(ix[k]));
            assert(z>=0&&z<.001);
            results[k]=I(ceil(1e12*z));
            lock_guard<mutex> lock(gate);cerr<<"verified "<<ix[k]<<" "<<results[k]<<endl;
        }
    };
    vector<thread> pool;
    for(int i=0;i<jobs;i++)pool.emplace_back(run);
    for(auto& a:pool)a.join();
    for(size_t k=0;k<ix.size();k++)
        cout<<"row "<<ix[k]<<" s "<<1000000000000LL+mesh[ix[k]][0]<<" residual "<<results[k]<<endl;
    I bound=*max_element(results.begin(),results.end());
    cout<<"maximum in 1e-12 units "<<bound<<endl;
    assert(bound<=120000000);
}
#endif
