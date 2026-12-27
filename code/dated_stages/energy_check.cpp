// Independent integral-lattice verification of the log comparison.
// Prices use binomial remainders and signs use a 3 by 3 matrix test.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using L=long long;
using Z=__int128;
constexpr L N=1000000000000LL;
L floorq(Z a,Z b){
    assert(b>0);
    Z y=a>=0?a/b:-((-a+b-1)/b);
    assert(y>=-(Z)1000000*N && y<=(Z)1000000*N);
    return (L)y;
}
struct I {
    L lo,hi;
    I(L a=0):lo(a*N),hi(a*N){assert(a>=-100000 && a<=100000);}
    I(L a,L b):lo(a),hi(b){assert(a<=b && a>=-1000000*N && b<=1000000*N);}
};
I raw(L a){return I(a,a);}
I q(L i){return raw(i*10000000LL);}
I operator+(I a,I b){return I(a.lo+b.lo,a.hi+b.hi);}
I operator-(I a){return I(-a.hi,-a.lo);}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    Z z[]={(Z)a.lo*b.lo,(Z)a.lo*b.hi,(Z)a.hi*b.lo,(Z)a.hi*b.hi};
    return I(floorq(*min_element(z,z+4),N),-floorq(-*max_element(z,z+4),N));
}
I operator/(I a,I b){
    assert(b.lo>0);
    return I(floorq((Z)a.lo*N,a.lo<0?b.lo:b.hi),-floorq(-(Z)a.hi*N,a.hi<0?b.hi:b.lo));
}
I sq(I x){I t=x*x;return I(max(0LL,t.lo),t.hi);}
I pos(I x){return I(max(0LL,x.lo),max(0LL,x.hi));}
I hull(I a,I b){return I(min(a.lo,b.lo),max(a.hi,b.hi));}
map<L,I> cacheW;
I w(L x){
    if(cacheW.count(x)) return cacheW[x];
    I t=raw(x-N);
    assert(abs(x-N)<=202*N/1000);
    // coefficients through degree 20. Tail <= .202^21/.798 < 10^-12.
    I y=1;
    for(int j=20;j>=1;j--) y=1+t*((q(36000)-(j-1))/j)*y;
    return cacheW[x]=y+I(-1,1);
}
I ypower(L x){return w(x)/raw(x);}
map<pair<L,L>,pair<I,I>> cacheEF;
pair<I,I> secant(L a,L b){
    if(a>b)swap(a,b);
    auto id=make_pair(a,b);
    auto at=cacheEF.find(id);
    if(at!=cacheEF.end())return at->second;
    if(b-a>=N/100000){
        return cacheEF[id]=make_pair((w(b)-w(a))/raw(b-a),(ypower(a)-ypower(b))/raw(b-a));
    }
    return cacheEF[id]=make_pair(q(36000)*hull(ypower(a),ypower(b)),q(64000)*hull(ypower(a)/raw(a),ypower(b)/raw(b)));
}
vector<L> knots,vals[4];
I eval(int col,L x){
    assert(x>=0 && x<=120*N);
    auto j=lower_bound(knots.begin(),knots.end(),x)-knots.begin();
    if(x==knots[j]) return raw(vals[col][j]);
    auto a=knots[j-1], b=knots[j];
    return raw(vals[col][j-1])+raw(vals[col][j]-vals[col][j-1])*(raw(x-a)/raw(b-a));
}
I alpha=q(36000),beta=q(96000),Srange=I(12044LL*10000000,12049LL*10000000);
I R1=q(104182),R2=q(103100),w1=q(99384),w2=q(104600);
I h=q(99000),k=q(1400),m=q(4900),gap=0;
I consumption(int i,I p,I a,I R,I W){
    I ell=q(80000+40000*i);
    I y=R*a+W*ell*p;
    I LL=pos((R*a+(W-w1)*ell*p)/R1);
    I U=pos((R*a+(W-w2)*ell*p)/R2);
    I C1=q(4000)*(y-w1*ell*p)+p*(raw(vals[i].back())-q(4000)*120*R1);
    I C2=q(4000)*(y+p*(w2/(R2-1)+(ell-1)*w2*q(80000)/(R2-q(80000))));
    L lo=C1.lo,hi=C2.hi;
    if(LL.lo<=120*p.hi){
        assert(p.hi>0);
        lo=(p*eval(i,(raw(LL.lo)/raw(p.hi)).lo)).lo;
    }
    if(U.hi<=120*p.lo && p.lo>0)
        hi=(p*eval(i+2,min(120*N,(raw(U.hi)/raw(p.lo)).hi))).hi;
    return I(lo,min(hi,y.hi));
}
struct Band{I rates; I mu[2]; I slope; I tilt[2]; I tau;};
L cells=0,leaves=0,restricted=0;
bool verify(int i,Band band,I x,I z,I p,I narrow=I(-1,0),int cdepth=0){
    I a=(1-p)/m;
    auto ee=secant(x.lo,z.lo),ff=secant(x.hi,z.hi);
    I price=hull(w(x.lo),w(x.hi));
    I R=q(92000)+Srange*hull(ypower(x.lo),ypower(x.hi));
    I r=q(92000)+Srange*hull(ypower(z.lo),ypower(z.hi));
    I c=cdepth ? narrow : consumption(i,p,a,R,price);
    I f=hull(ff.first,ee.first),v=z-x,e=hull(ff.second,ee.second)*Srange;
    I ell=q(80000+40000*i);
    I M=f*ell*p-e*a,U=1+m*((R-1)*a+price*ell*p-c),V=1-band.tilt[i]*c;
    if(U.lo<=0 || c.lo<=0)return false;
    I T=h*hull(ff.second,ee.second)*band.tau*q(56250)*(band.mu[i]*p+band.slope*a);
    I A=U*(1+k),B=r*((h-U)-2*k*U)+h*e*v*V;
    // Expand the principal minors before interval evaluation.
    I j=h*e*v*V;
    I P=4*U*k*r*h*((-e*v)+R*(1-beta*(1+k)))-sq(r*(h-U))-j*(2*B-j);
    P=P+4*A*gap*h*beta*R*r;
    I Q=4*A*T*sq(c)-sq(U*M)+T*c*v*(2*U*(1+2*k)*M-T*c*v);
    I S=4*A*h*e*c*V+2*U*M*(r*(h*(1+2*k)-U)+(1+2*k)*j)-2*B*T*c*v;
    if(P.lo>0 && Q.lo>0){
    if((4*P*Q-sq(S)).lo>0)return true;
    if(S.lo>0 && v.lo>0 && (v*S-2*P*a).lo>=0){
        if((Q*v-S*a).lo>0 || (P*sq(a)+Q*sq(v)-S*v*a).lo>0){
            ++restricted;return true;
        }
    }
    }
    if(cdepth<9 && c.hi-c.lo>5000000LL && x.hi-x.lo<N/100 && z.hi-z.lo<N/100){
        L t=(c.hi+c.lo)/2;
        return verify(i,band,x,z,p,I(c.lo,t),cdepth+1) && verify(i,band,x,z,p,I(t,c.hi),cdepth+1);
    }
    return false;
}
void cover(int i,Band band,I x,I z,I p,int depth=0){
    ++cells;
    if(verify(i,band,x,z,p)){++leaves;return;}
    if(depth>=65){
        cerr<<"unresolved "<<i<<" x "<<x.lo<<" "<<x.hi<<" z "<<z.lo<<" "<<z.hi<<" p "<<p.lo<<" "<<p.hi<<endl;
        exit(1);
    }
    L dx=x.hi-x.lo,dz=z.hi-z.lo,dp=4*(p.hi-p.lo);
    if(dp>=dx && dp>=dz){
        L t=(p.lo+p.hi)/2;cover(i,band,x,z,I(p.lo,t),depth+1);cover(i,band,x,z,I(t,p.hi),depth+1);
    }else if(dx>=dz){
        L t=(x.lo+x.hi)/2;cover(i,band,I(x.lo,t),z,p,depth+1);cover(i,band,I(t,x.hi),z,p,depth+1);
    }else{
        L t=(z.lo+z.hi)/2;cover(i,band,x,I(z.lo,t),p,depth+1);cover(i,band,x,I(t,z.hi),p,depth+1);
    }
}
int main(int argc,char** argv){
    assert(argc==3||argc==4);
    ifstream file(argv[1]); L x,y;
    while(file>>x){
        knots.push_back(x*100);
        for(int i=0;i<4;i++){file>>y;assert(file && y>0);vals[i].push_back(y*100);}
    }
    assert(knots.size()==3651 && knots.front()==0 && knots.back()==120*N);
    for(auto &c:vals)assert(is_sorted(c.begin(),c.end()));
    ifstream in(argv[2]);
    vector<array<L,4>> seen;
    int date=argc==4?atoi(argv[3]):55;
    assert(date==1||date==8||date==17||date==55||date==61||date==62);
    L minx=983000,maxx=1133000;
    if(date==1){minx=860000;R1=q(105300);w1=q(94700);}
    if(date==8){minx=927000;R1=q(104650);w1=q(97300);}
    if(date==17){minx=962000;R1=q(104352);w1=q(98615);}
    if(date==61){maxx=1202000;R2=q(102690);w2=q(106900);}
    if(date==62){maxx=1153000;R2=q(102990);w2=q(105300);}
    I ks[55]; ks[54]=q(1400);
    auto increment=[](int t){return raw((t<8?480:t<17?175:45)*1000000LL);};
    for(int t=54;t>=1;t--)ks[t-1]=ks[t]-increment(t);
    assert(ks[0].lo>0);
    vector<I> endpoints{k};
    if(date<55){gap=increment(date);endpoints={ks[date],ks[date==1?7:date==8?16:54]};}
    if(date==61){gap=q(16);endpoints={q(888),q(1176)};}
    if(date==62){gap=q(4);endpoints={q(1180),q(1400)};}
    L area=0;
    while(in>>x){
        L v[48]={x};
        for(int i=1;i<48;i++){in>>v[i];assert(in && abs(v[i])<5000000);}
        assert(minx<=x && x<v[1] && v[1]<=maxx && minx<=v[2] && v[2]<v[3] && v[3]<=maxx);
        for(auto a:seen) assert(a[0]>=v[1]||a[1]<=x||a[2]>=v[3]||a[3]<=v[2]);
        seen.push_back({x,v[1],v[2],v[3]});
        area+=(v[1]-v[0])*(v[3]-v[2]);
        I xx(x*1000000,v[1]*1000000),zz(v[2]*1000000,v[3]*1000000);
        auto read=[&](int col){return raw(v[col]*1000000);};
        I tau=read(4),slope=read(5);
        assert(slope.lo>0 && tau.lo>0 && (q(467100)*Srange).lo>q(56250).hi);
        I amount=q(467100)*xx*slope;
        for(int last=0;last<2;last++){
            I prob=q(last?10000:90000);
            I boundaries[7]={0,q(6000),q(30000),1,2,4,7};
            L cap=-N;
            for(int j=0;j<7;j++){
                int col=6+21*last+3*j;
                I shift=read(col),a=read(col+1),b=read(col+2);
                cap=max(cap,(prob*a+(1-prob)*b).hi);
                I pp(j==6?0:(1/(1+m*boundaries[j+1])).lo,(1/(1+m*boundaries[j])).hi);
                Band band{zz,{a,b},slope,{tau+shift*(1-prob),tau-shift*prob},tau};
                for(I v:endpoints){k=v;for(int i=0;i<2;i++)cover(i,band,xx,zz,pp);}
            }
            amount=amount+raw(cap)/2;
        }
        assert(amount.hi<(date>55?996000000000LL:981000000000LL) && (date!=55 || amount.hi<=980609958910LL));
        assert(tau.lo>=N && tau.hi<=1048000000000LL);
        cout<<"box "<<seen.size()<<" cumulative leaves "<<leaves<<" charge ceiling [1e-12] "<<amount.hi<<endl;
    }
    assert(area==(maxx-minx)*(maxx-minx));
}
