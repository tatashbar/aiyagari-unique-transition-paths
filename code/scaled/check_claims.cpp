// Independent consumption verification. Usage: check_claims claims
// The input is the complete text table sent to the energy programs.
// Reconstruct the synthetic prices independently and use the cash
// Lipschitz cones for saving, from both neighboring thresholds.
#include <cstdint>
#include <cstdlib>
#include <string>
#include <array>
#include <map>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;
using Word=int64_t;
using Big=__int128_t;
constexpr Word Q=10000000000LL;
void check(bool ok) { if(!ok){cerr<<"FAIL invalid consumption input or arithmetic\n";exit(1);} }
Word scaled(const string& s){
    int digits=-1;
    bool neg=s[0]=='-';
    Big n=0;
    for(size_t j=neg;j<s.size();++j){
        char x=s[j];
        if(x=='.'){check(digits<0);digits=0;continue;}
        check(x>='0'&&x<='9'&&n<100*Q);
        n=10*n+x-'0';
        if(digits>=0)++digits;
    }
    check(digits<=10);
    for(int i=max(digits,0);i<10;i++)n*=10;
    check(n<=100*Q);
    return neg?-Word(n):Word(n);
}
Word quotient(Big a,Big b,bool up) {
    check(a>=0 && b>0 && a<Big(100*Q)*b);
    return Word((a+(up?b-1:0))/b);
}
// Unsigned integers in base 10^10; only multiply by a single small factor.
struct Exact {
    array<Word,27> digit={};
    Exact(Word x,int power,int shift=0) {
        digit[shift]=1;
        for(int k=0;k<power;++k){
            Big carry=0;
            for(int i=shift;i<=shift+k+1;++i){
                carry+=Big(x)*digit[i];
                digit[i]=carry%Q;
                carry/=Q;
            }
            check(carry==0);
        }
    }
    bool le(const Exact& rhs)const{
        for(int i=26;i>=0;--i)if(digit[i]!=rhs.digit[i])return digit[i]<rhs.digit[i];
        return true;
    }
};
Word wage(Word x,bool up){
    check(838*Q/1000<=x && x<=1301*Q/1000);
    static map<Word,Word> cache;
    if(!cache.count(x)){
        Exact target(x,9,16);
        Word l=Q/2,r=2*Q;
        while(l+1<r){
            Word m=(l+r)/2;
            if(Exact(m,25).le(target))l=m;
            else r=m;
        }
        check(Exact(l,25).le(target)&&!Exact(r,25).le(target));
        cache[x]=l;
    }
    return cache[x]+up;
}
Word gross(Word x,bool up){
    return 92*Q/100 + quotient(Big(Q)*(up?12049:12044)*wage(x,up),100000*x,up);
}
Word nextX(Word x,bool up){
    const Word a=984*Q/1000;
    if(up)return min<Word>(1301*Q/1000,quotient(92*x,100,true)+(x<a?98:99)*986*(Q/1000000));
    Word h=x<a?90:87;
    return (h*x+(100-h)*a)/100;
}

const vector<Word> wealth=[]{
    vector<Word> z;
    for(int j=0;j<1600;j++)z.push_back(j*(Q/400));
    for(int j=400;j<1500;j++)z.push_back(j*(Q/100));
    for(int j=300;j<=1200;j++)z.push_back(j*(Q/20));
    return z;
}();
using Data=array<vector<Word>,2>;
using Bounds=array<Word,2>;
constexpr int N=200;
struct Policy{
    Data current;
    Bounds intercept;
    Policy(Word x0,Word x1,bool upper){
        check(x0<=x1);
        Word x=upper?x1:x0;
        Word R[N+1],W[N+1];
        for(int t=0;t<=N;t++){
            W[t]=wage(x,upper);
            R[t]=t==0?gross(upper?x0:x1,upper):gross(x,!upper);
            check(W[t]>=15*Q/16&&W[t]<=11*Q/10&&R[t]>=102*Q/100&&R[t]<=1056*Q/1000);
            x=nextX(x,upper);
        }
        auto size=wealth.size();
        Data prev;
        vector<Word> threshold(size);
        for(int i=0;i<2;i++){
            intercept[i]=upper?27*Q/10:Q/2;
            prev[i].resize(size);
            for(Word b:wealth)current[i].push_back(intercept[i]+quotient(Big(b)*R[N],25*Q,upper));
        }
        for(int t=N-1;t>=0;--t){
            prev.swap(current);
            Bounds old=intercept;
            for(int i=0;i<2;i++){
                Word income=quotient((4+2*i)*W[t],5,upper);
                // 1/25 times labor income plus the conditional mean divided by R'.
                if(upper)intercept[i]=quotient(Big(2)*income*R[t+1]+Big(5*Q)*(9*old[i]+old[1-i]),50*R[t+1],true);
                for(size_t j=0;j<size;j++){
                    Word stay=prev[i][j],move=prev[1-i][j];
                    check(0<stay&&stay<100*Q&&0<move&&move<100*Q);
                    Big top=Big(125*Q)*stay*move;
                    Big bot=Big(12)*R[t+1]*(stay+9*move);
                    threshold[j]=wealth[j]+quotient(top,bot,upper);
                    check(!j||threshold[j-1]<threshold[j]);
                }
                // At a lower (upper) threshold actual saving <= (>=) its knot.
                // Extend each inequality by monotonicity and the .96 slope.
                size_t j=0;
                for(size_t a=0;a<size;++a){
                    Word principal=quotient(Big(R[t])*wealth[a],Q,upper);
                    Word cash=income+principal;
                    while(j<size && threshold[j]<=cash)++j;
                    Word saving;
                    if(upper){
                        saving=j?wealth[j-1]:0;
                        if(j<size)saving=max(saving,wealth[j]-(24*(threshold[j]-cash)+24)/25);
                        current[i][a]=min(cash-saving,intercept[i]+(principal+24)/25);
                    }else{
                        saving=j<size?wealth[j]:cash;
                        if(j)saving=min(saving,wealth[j-1]+(24*(cash-threshold[j-1])+24)/25);
                        current[i][a]=cash-saving;
                    }
                }
            }
        }
        for(auto& line:current)
            for(size_t j=0;j<size;++j)
                line[j]-=quotient(Big(wealth[j])*R[0],25*Q,!upper);
    }
    Word get(int state,Word b)const{
        if(b==-Q)return intercept[state];
        auto k=lower_bound(wealth.begin(),wealth.end(),b);
        check(k!=wealth.end()&&*k==b);
        return current[state][k-wealth.begin()];
    }
};
int main(int argc,char** argv){
    check(argc==2);
    ifstream in(argv[1]);
    string line;
    check(bool(getline(in,line)));
    Word last0=0,last1=0;
    size_t rows=0,groups=0;
    int state;
    string l,r,p,P,a,A,c,C,t,s,m;
    map<pair<Word,Word>,pair<Policy,Policy>> policies;
    while((in>>ws).peek()!=EOF){
        check(bool(in>>state>>l>>r>>p>>P>>a>>A>>c>>C>>t>>s>>m));
        check(state==0||state==1);
        Word x=scaled(l),y=scaled(r);
        if(x!=last0||y!=last1){
            check(x==848*Q/1000||x==last1);
            policies.emplace(make_pair(x,y),make_pair(Policy(x,y,false),Policy(x,y,true)));
            ++groups;
            last0=x;last1=y;
        }
        auto &pair=policies.at({x,y});
        Word left=scaled(a),right=scaled(A);
        check(left>=0&&(right==-Q||right>left));
        Word low=pair.first.get(state,left),high=pair.second.get(state,right);
        ++rows;
        if(!(scaled(c)<=low&&low<=high&&high<=scaled(C))){
            cerr<<"FAIL consumption row "<<rows<<" x "<<l<<" state "<<state<<" b "<<a<<" through "<<A
                <<" claims "<<scaled(c)<<" "<<scaled(C)<<" replay "<<low<<" "<<high<<"\n";
            return 1;
        }
    }
    check(in.eof()&&rows==403686&&groups==89&&last1==1293*Q/1000);
    cout<<"PASS independent consumption bounds, "<<rows<<" claims across "<<groups<<" reference price cells\n";
}
