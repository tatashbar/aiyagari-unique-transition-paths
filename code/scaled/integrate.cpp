// Conditional CDF comparison and quantile integration.
// Usage: integrate ANNUAL_DIR FEE_TABLE [FEE_TABLE ...].
// Rows are 14000 ordinary bins, then zero. Each row holds five
// (low,high) pairs of signed fees in units 1e-12.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
using namespace std;
using N=int64_t;
using W=__int128_t;
using M=uint64_t;
constexpr M UNIT=1000000000000000000ULL;
constexpr N Q=100000000000000LL;
constexpr int BIN=20, NS=14000, NG=BIN*NS, STEPS=8000;
constexpr N GRID=Q/2000;
using Distribution=vector<array<M,2>>;
void require(bool v){if(!v){cerr<<"FAIL invalid stationary integration input\n";exit(1);}}
N decimal(const string& s){
    auto k=s.find('.');
    require(k>=1&&k<=3&&s.size()==k+15);
    N out=0;
    for(size_t i=0;i<s.size();i++) if(i!=k){
        require(s[i]>='0'&&s[i]<='9');
        out=out*10+s[i]-'0';
    }
    require(out<=500*Q);
    return out;
}
struct Knot{N b,save[2];};
Distribution cdf(const string& base,bool upper){
    const N R=upper?104049:104044;
    ifstream file(base+"/R"+to_string(R)+".txt");
    vector<Knot> map;
    while((file>>ws).peek()!=EOF){
        N row[5];
        for(N &x:row){
            string text;require(bool(file>>text));x=decimal(text);
        }
        Knot k;
        k.b=row[0];
        require(k.b%100000==0);
        if(!map.empty())require(map.back().b<k.b);
        for(int i=0;i<2;i++){
            // Upper consumption gives the lower saving map.
            k.save[i]=(k.b/100000)*R+(4+2*i)*(Q/5)-row[(upper?1:3)+i];
            require(k.save[i]>=0);
            if(!map.empty())require(map.back().save[i]<=k.save[i]);
        }
        map.push_back(k);
    }
    require(file.eof()&&map.size()>=2&&map.front().b==0&&map.back().b==400*Q);
    // For each threshold y, pre[y][i] counts nodes at which rounded
    // saving in state i does not exceed y-1.
    vector<array<int,2>> pre(NG+2);
    for(int i=0;i<2;i++){
        size_t k=1;
        for(int x=0;x<=NG;x++){
            N b=GRID*x;
            while(map[k].b<b)++k;
            auto &a=map[k-1],&c=map[k];
            W z=W(c.b-b)*a.save[i]+W(b-a.b)*c.save[i];
            W den=W(c.b-a.b)*GRID;
            require(0<=z&&z<=NG*den);
            int out=(z+(upper?den-1:0))/den;
            pre[out+1][i]++;
        }
        for(int y=1;y<=NG+1;y++)pre[y][i]+=pre[y-1][i];
        require(pre[NG+1][i]==NG+1);
    }
    // Index 0 denotes CDF below wealth zero. Other indices are 1 + node.
    Distribution law(NG+2),dest(NG+2);
    for(int y=upper?NG+1:1;y<=NG+1;y++)law[y]={UNIT,UNIT};
    const M bias=upper?0:9;
    for(int t=0;t<STEPS;t++){
        for(int y=1;y<=NG+1;y++){
            M l=law[pre[y][0]][0],h=law[pre[y][1]][1];
            dest[y][0]=(9*l+h+bias)/10;
            dest[y][1]=(l+9*h+bias)/10;
        }
        dest.swap(law);
    }
    for(int i:{0,1}){
        require(law[0][i]==0&&law[NG+1][i]==UNIT);
        for(int j=1;j<=NG+1;j++)require(law[j][i]>=law[j-1][i]);
    }
    return law;
}
struct Parcel{int first,last,state;M size;};
vector<Parcel> intervals(const string &base) {
    auto lo=cdf(base,false);
    auto hi=cdf(base,true);
    vector<Parcel> result;
    for(int i:{0,1}){
        int a=0,b=0;
        M p=0;
        while(p<UNIT){
            while(lo[a+1][i]<=p)++a;
            while(hi[b+1][i]<=p)++b;
            require(a<=b);
            M z=min(lo[a+1][i],hi[b+1][i]);
            // Bin j is [j/100,(j+1)/100), except 140 is assigned to
            // the last bin. Use index -1 for the singleton at zero.
            int left=a==0?-1:min(NS-1,a/BIN);
            int right=b==0?-1:min(NS-1,b/BIN);
            if(!result.empty() && result.back().first==left &&
               result.back().last==right && result.back().state==i)
                result.back().size+=z-p;
            else result.push_back({left,right,i,z-p});
            p=z;
        }
    }
    return result;
}
void integrate(const vector<Parcel> &ranges,const string &path) {
    ifstream input(path);
    vector<array<N,10>> fees(NS+1);
    for(auto &row:fees)for(N &num:row)require(bool(input>>num));
    require((input>>ws).peek()==EOF);
    W total[5]={};
    for(auto [a,b,i,p]:ranges){
        for(int k=0;k<5;k++){
            auto value=[&](int j){return fees[j<0?NS:j][2*k+i];};
            N bound=value(a);
            for(int j=a+1;j<=b;j++)
                bound=k==1?min(bound,value(j)):max(bound,value(j));
            total[k]+=W(p)*bound;
        }
    }
    const W denom=W(2000)*UNIT;
    cout<<"PASS integration A (1e-9)";
    for(int k=0;k<5;k++){
        W t=total[k],z=t/denom;
        if(k==1&&t%denom<0)z--;
        if(k!=1&&t%denom>0)z++;
        require(INT64_MIN<z&&z<INT64_MAX);
        cout<<' '<<N(z);
    }
    cout<<'\n';
}
int main(int argc,char** argv){
    require(argc>=3);
    auto bounds=intervals(argv[1]);
    for(int n=2;n<argc;n++)integrate(bounds,argv[n]);
}
