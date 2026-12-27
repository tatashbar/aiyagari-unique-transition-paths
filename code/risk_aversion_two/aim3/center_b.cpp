// Independent all-integer center test. Witness blocks have a 10^-13 lattice.
#include <bits/stdc++.h>
#include <cassert>
using namespace std;
using I=long long;
using Z=__int128_t;
using Knot=array<I,3>;
using Data=vector<Knot>;
constexpr I P=10000000000000000LL;
constexpr I RL=10390110223000000LL,RH=10390110235000000LL;
struct Price {I x[2],w[2],r[2];};
vector<Price> prices;
Data stationary[4];
vector<Data> trial;
int T;
constexpr I top=151*P;
I over(Z a,I b,bool hi){
    assert(b>0&&a>=0);
    return (a+(hi?b-1:0))/b;
}
I lin(I l,I h,I x,I y,I a,bool hi){
    assert(l<=a&&a<=h&&x>=0&&y>=0);
    return over(Z(a-l)*y+Z(h-a)*x,h-l,hi);
}
I cash(I x,int i,I r,I w,bool hi){
    return over(Z(x)*r+Z(P/5)*(4+2*i)*w,P,hi);
}
struct Pair {I c,L,H;};
void polynomial(Pair a,Pair b,int i,I rate,bool upper){
    // beta*r*c^2*(p H^2+(1-p)L^2)-L^2 H^2 in the Bernstein basis.
    int weight=i?1:9;
    I z=over(Z(24)*rate,25,!upper);
    I C[3],L[3],H[3],B[3];
    for(int j=0;j<3;j++){
        auto x=j?a:b,y=j==2?a:b;
        C[j]=over(Z(x.c)*y.c,P,!upper);
        L[j]=over(Z(x.L)*y.L,P,upper);
        H[j]=over(Z(x.H)*y.H,P,upper);
        I ll=over(Z(x.L)*y.L,P,!upper);
        I hh=over(Z(x.H)*y.H,P,!upper);
        B[j]=over(Z(z)*(Z(weight)*hh+Z(10-weight)*ll),10*P,!upper);
    }
    auto term=[&](int j,int k){return Z(C[j])*B[k]-Z(L[j])*H[k];};
    auto ok=[&](Z v){return upper?v>=0:v<=0;};
    if(!(ok(term(0,0))&&ok(term(2,2))&&ok(term(0,1)+term(1,0))&&
        ok(term(1,2)+term(2,1))&&ok(term(0,2)+4*term(1,1)+term(2,0)))){
        cerr<<"Euler failed "<<i<<" "<<upper<<" "<<a.c<<" "<<b.c<<" "<<a.L<<" "<<a.H<<" "<<rate<<endl;
        abort();
    }
}
void verify(const Data& d,const Data& next,int i,I rate,I wage,I tomorrow,bool upper){
    size_t j=1;
    I prev=0,pc=0;
    for(size_t k=0;k<d.size();k++){
        I c=d[k][i+1],s=cash(d[k][0],i,rate,wage,upper)-c;
        if(!upper&&s<0){cerr<<"s<0 "<<s<<" "<<k<<endl;abort();}
        if(k>0&&max(prev,s)>=0){
            I lo=min(prev,s),hi=max(prev,s),l=prev<=s?pc:c,h=prev<=s?c:pc;
            assert(hi<=next.back()[0]);
            I x=max(lo,I(0));
            while(j>1&&next[j-1][0]>x)--j;
            while(next[j][0]<x)++j;
            auto point=[&](I z,I v){
                Pair u{v,0,0};
                auto p=next[j-1],q=next[j];
                u.L=lin(p[0],q[0],p[1],q[1],z,upper);
                u.H=lin(p[0],q[0],p[2],q[2],z,upper);
                return u;
            };
            Pair f=point(x,x==lo?l:lin(lo,hi,l,h,x,!upper));
            while(next[j][0]<hi){
                I y=next[j][0];
                Pair g{lin(lo,hi,l,h,y,!upper),next[j][1],next[j][2]};
                if(y>x)polynomial(f,g,i,tomorrow,upper);
                f=g;x=y;++j;
            }
            polynomial(f,point(hi,h),i,tomorrow,upper);
        }
        prev=s;pc=c;
    }
}
void verifyData(int id,int t,const Data& d){
    bool hi=id%2;
    I rate=t<0?(id<2?RL:RH):prices[t].r[hi];
    I wage=t<0?P:prices[t].w[hi];
    I tom=t<0?rate:prices[t+1].r[!hi];
    Data terminal;
    if(t==T-1){
        terminal=stationary[hi?1:2];
        for(auto& p:terminal)for(int j=1;j<=2;j++)
            p[j]+=(hi?1:-1)*over(Z(RH-RL)*p[0],P,true);
        for(size_t k=1;k<terminal.size();k++)for(int j=1;j<=2;j++)assert(terminal[k][j]>=terminal[k-1][j]);
    }
    auto& next=t<0?d:(t==T-1?terminal:trial[t+1]);
    for(int i=0;i<2;i++)verify(d,next,i,rate,wage,tom,hi);
}
#include "icx.h"
void witness(int);
thread workers[4];
int calls=0;
void receive(int id,int t,const Data& raw){
    assert(calls<4?(id==calls&&t==-1):(id==4+(calls-4)/T&&t==T-1-(calls-4)%T));
    calls++;
    if(t<0||t%100==0)cout<<"verify "<<id<<" "<<t<<endl;
    assert(id>=0&&id<6&&((id<4&&t==-1)||(id>=4&&0<=t&&t<T)));
    Data& d=t<0?stationary[id]:trial[t];
    d=raw;
    assert(d.size()>1&&d[0][0]==0);
    for(size_t k=0;k<d.size();k++){
        auto& p=d[k];
        assert(p[0]>=0&&p[0]<=top/1000);
        for(int j=1;j<=2;j++)assert(p[j]>0&&p[j]<9*P/1000);
        for(auto& v:p)v*=1000;
        if(k){assert(p[0]>d[k-1][0]);for(int j=1;j<=2;j++)assert(p[j]>=d[k-1][j]);}
    }
    verifyData(id,t,d);
    if(id<4)workers[id]=thread(invariant,id,5400);
    if(id==4&&t==0){
        for(auto& a:workers)a.join();
        for(auto& r:reports)cout<<r<<endl;
    }
    if(t==0)path(id==4);
}
int main(int argc,char**argv){
    cin>>T;assert(cin&&T>0);
    prices.resize(T+1);
    for(auto& p:prices){
        cin>>p.x[0]>>p.x[1]>>p.w[0]>>p.w[1]>>p.r[0]>>p.r[1];
        assert(cin&&P<p.r[0]&&p.r[0]<=p.r[1]&&p.r[1]<11*P/10);
    }
    trial.resize(T);
    setup(13500);
    residual.resize(T+1);
    witness(stoi(argv[1]));
    assert(calls==4+2*T);
    finish();
}
