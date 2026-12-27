// Direct interpolation and the harmonic mean cL*cH/sqrt(p*cH^2+(1-p)*cL^2).
// Input prices and output thresholds on a 10^-12 grid. With binary64 nearest,
// each input cash uses exact scaled integers plus a 1e-11 outward error.
// Interpolation and means stay in [0,400]. Interpolate with positive weights
// using exact integer distances. The 2e-11 guards cover 100 operations each
// with error <=400*2^-52. Compile -ffp-contract=off, no fast math.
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
    if(a<=0||b<=0)return 0; return a*b/sqrt((i?.1:.9)*b*b+(i?.9:.1)*a*a);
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
                low[k][i]=(u.eval(m,i,index[k][i])-20)/(g[k][1]+.002*e*e);
            }
            I m=max(high[0],high[1]);
            double c=u.eval(m,i+2,index[0][i+2])+20;
            upp[i]=max((c-p*(m-high[0]))/g[0][0],(c-p*(m-high[1]))/g[1][0]);
        }
        for(int i=0;i<2;i++){
            auto& d=v.d[z];
            d[i]=I(min(mean(low[0][0],low[0][1],i),mean(low[1][0],low[1][1],i)))-20;
            d[i]=max(I(0),d[i]);
            d[i+2]=I(mean(upp[0],upp[1],i))+21;
            assert(0<=d[i]&&d[i]<=d[i+2]&&d[i+2]<=200*P);
            if(z){
                d[i]=max(d[i],v.d[z-1][i]);
                d[i+2]=max(d[i+2],v.d[z-1][i+2]);
            }
        }
    }
}
void output(int t,const Tab& u,string dir){
    cout<<"date "<<t<<" at zero";
    for(I d:u.d[0])cout<<" "<<d;
    if(dir!="-"){
        ifstream in(dir+"/d"+to_string(t)+".txt");
        assert(in);
        I worst=200*P;
        for(int z=0;z<=N;z++){
            I q;in>>q; assert(in&&q*1000==dx*z);
            for(int j=0;j<4;j++){
                I d;in>>d;assert(in&&0<=d&&d<=200000000000LL);
                worst=min(worst,(j<2?1:-1)*(u.d[z][j]-1000*d));
            }
        }
        cout<<" minimum containment "<<worst;
        assert(worst>=0);
    }
    cout<<endl;
}
#include "law.h"
int main(int argc,char** argv){
    static_assert(numeric_limits<double>::is_iec559);
    string dir=argc>1?argv[1]:"-";
    int m;cin>>s0>>s1>>m; slope=m/1.e9;
    for(int t=-1;t<=96;t++){
        Prices& a=prices[t+1];int tt;
        cin>>tt>>a.e;assert(cin&&tt==t);
        for(int k=0;k<2;k++){
            cin>>a.w[k][0]>>a.w[k][1]>>a.r[k][0]>>a.r[k][1]>>a.g[k][0]>>a.g[k][1];assert(cin);
        }
    }
    vector<Tab> all(98);
    for(int t:{-1,96}){
        p=.038;
        Tab u,v;
        auto step=[&](int i){back(prices[i+1],u,v);swap(u,v);};
        for(int n=0;n<500;n++)step(t);
        output(t,u,dir);
        all[t+1]=u;
        for(int i=t-1;i>=0;i--){
            if(i==62)p=slope;step(i+1);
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
    if(argc==2&&dir!="-")laws(all,dir);
}
