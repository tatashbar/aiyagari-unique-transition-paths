#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
using namespace std;
using I=long long;
constexpr I P=1000000000000LL,dx=P/200;
constexpr int N=32000;
struct Prices {
    I e,w[2][2],r[2][2],g[2][2];
};
Prices prices[98];
int s0,s1;double slope,p;
struct Tab {
    // columns loL loH hiL hiH
    vector<array<I,4>> d;
    Tab():d(N+1,{0,0,200*P,200*P}){}
    I knot(int k,int j) const {return k*dx+d[k][j];}
    double eval(I m,int j,int& k) const {
        while(k<=N&&knot(k,j)<=m)k++;
        if(k==0)return double(m);
        if(k==N+1){
            if(j<2)return d[N][j]+p*(m-knot(N,j));
            return double(m-N*dx);
        }
        if(j>=2)return min(double(m-(k-1)*dx),double(m-k*dx)+(1-p)*(knot(k,j)-m));
        I a=m-knot(k-1,j),b=knot(k,j)-m;
        return (double(a)*d[k][j]+double(b)*d[k-1][j])/(a+b);
    }
};
double mean(double a,double b,int i){
    if(a<=0||b<=0)return 0;
    // A floating proposal, certified by cross multiplication.
    double l=a*a*a,h=b*b*b,den=(i?.1:.9)*h+(i?.9:.1)*l;
    double y=cbrt((l*h)/den);
    assert(y>0 && y<200*P); if(y<=10){assert(20.*20.*20.*den>l*h);return 0;}
    assert((y-10)*(y-10)*(y-10)*den<l*h && (y+10)*(y+10)*(y+10)*den>l*h);
    return y;
}
void back(const Prices& a,const Tab& u,Tab& v){
    int index[2][4]={};
    double e=a.e/double(P);
    double w[2][2],r[2][2],g[2][2];
    for(int k=0;k<2;k++)for(int j=0;j<2;j++){
        w[k][j]=double(a.w[k][j]);
        r[k][j]=double(a.r[k][j]);
        g[k][j]=double(a.g[k][j])/P;
    }
    for(int z=0;z<=N;z++){
        double b=z/200.;
        double low[2][2],upp[2];
        for(int i=0;i<2;i++){
            double ell=i?1.2:.8;
            I high[2];
            for(int k=0;k<2;k++){
                I m=I(r[k][0]*b+ell*w[k][0]-.60*e*e*P)-10;
                high[k]=I(r[k][1]*b+ell*w[k][1])+11;
                low[k][i]=(u.eval(m,i,index[k][i])-80)/(g[k][1]+.002*e*e);
            }
            I m=max(high[0],high[1]);
            double c=u.eval(m,i+2,index[0][i+2])+80;
            upp[i]=max((c-p*(m-high[0]))/g[0][0],(c-p*(m-high[1]))/g[1][0]);
        }
        for(int i=0;i<2;i++){
            auto& d=v.d[z];
            d[i]=I(min(mean(low[0][0],low[0][1],i),mean(low[1][0],low[1][1],i)))-80;
            d[i]=max(I(0),d[i]);
            d[i+2]=I(mean(upp[0],upp[1],i))+81;
            assert(0<=d[i]&&d[i]<=d[i+2]&&d[i+2]<=200*P);
            if(z){
                d[i]=max(d[i],v.d[z-1][i]);
                d[i+2]=max(d[i+2],v.d[z-1][i+2]);
            }
        }
    }
}
void output(int t,const Tab& u,const string& dir){
    ofstream out(dir+"/d"+to_string(t)+".txt");assert(out);
    for(int z=0;z<=N;z++){
        out<<z*(dx/1000);
        for(int j=0;j<4;j++)out<<" "<<(u.d[z][j]+(j>=2?999:0))/1000;
        out<<"\n";
    }
    out.close();assert(out);cout<<"PASS threshold "<<t<<endl;
}
#include "law.h"
using W=__int128_t;
I down(W a,I b){return a/b;}
I up(W a,I b){return (a+b-1)/b;}
W cube(I a){return W(a)*a*a;}
I cube_floor(W a){
    I lo=0,hi=2*P;
    while(hi-lo>1){
        I mid=(lo+hi)/2;
        if(cube(mid)<=a)lo=mid;else hi=mid;
    }
    return lo;
}
void getprice(I x,Prices& a,int k,I m){
    auto power=[](I b,int n,bool higher){
        W r=W(P)*100000;
        for(int i=0;i<n;i++)r=(r*b+(higher?P-1:0))/P;
        return r;
    };
    I l=0,h=2*P;
    while(h-l>1){
        I b=(l+h)/2;
        if(power(b,25,true)<=power(x,9,false))l=b;else h=b;
    }
    while(power(h,25,false)<power(x,9,true))h++;
    a.w[k][0]=l;
    a.w[k][1]=h;
    I r=a.r[k][0]=920000000000LL+down(W(l)*117347675200LL,x);
    I R=a.r[k][1]=920000000000LL+up(W(h)*117347678000LL,x);
    I g=a.g[k][0]=cube_floor(W(r)*P*P*24/25);
    a.g[k][1]=cube_floor(W(R)*P*P*24/25)+1;
    assert(g>990000000000LL);
    I d=P;
    for(I factor:{r,r,P-m,P-m,P-m})d=down(W(d)*factor,P);
    assert(d>=960000000000LL);
}
void load(const string& dir){
    ifstream f(dir+"/band");I m;
    f>>s0>>s1>>m; assert(f&&(m==36000000||m==27000000)&&861<=s0&&s0<=s1&&s1<=1180);
    slope=m/1.e9;
    for(int t=-1;t<=96;t++){
        I l=0,h=0;
        if(t>=0)f>>l>>h;
        assert(f&&-141000000<=l&&l<=h&&h<=182000000);
        Prices& a=prices[t+1];a.e=1000*(h-l);
        I q=(t<0||t>=(s1>1100?95:63)?37000000:m)*1000;
        getprice(P+l*1000,a,0,q);
        getprice(P+h*1000,a,1,q);
    }
}
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559);
    assert(argc==2);string dir(argv[1]);load(dir);
    vector<Tab> all(98);
    for(int t:{-1,96}){
        p=.037;
        Tab u,v;
        auto step=[&](int i){back(prices[i+1],u,v);swap(u,v);};
        for(int n=0;n<500;n++)step(t);
        output(t,u,dir);
        all[t+1]=u;
        for(int i=t-1;i>=0;i--){
            if(i==(s1>1100?94:62))p=slope;step(i+1);
            all[i+1]=u;
            if(i==64||i==32||i==16||i==8||i==4||i==0){
                auto hull=u;
                for(int a=i+1;a<=min(96,max(4,2*i));a++)
                    for(int b=0;b<=N;b++)for(int k=0;k<4;k++)
                        hull.d[b][k]=k<2?min(hull.d[b][k],all[a+1].d[b][k]):max(hull.d[b][k],all[a+1].d[b][k]);
                output(i,hull,dir);
            }
        }
    }
    laws(all,dir);
}
