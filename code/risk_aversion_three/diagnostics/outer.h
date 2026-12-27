namespace check {
using A=array<double,2>;
struct Bound{double c,d;};
using Both=array<Bound,2>;
constexpr double pad=2e-11;
constexpr int T=700;
int n;
vector<double>X;
vector<Both> terminal[2];
double lowR,highR;
struct Price{double x,w,r[2];};
Price price(I v){
    assert(-181000000000LL<=v&&v<=181000000000LL);
    double t=v*1e-12,x=1+t,w=1,h=1;
    for(int k=1;k<=29;k++){h*=t*(1.36-k)/k;w+=h;}
    return {x,w,{.92+(lowR-.92)*w/x-2e-14,.92+(highR-.92)*w/x+2e-14}};
}
void init(int points){
    lowR=RL*1e-15;highR=RH*1e-15;
    double m=1+3*(highR-lowR);
    n=points;X.resize(n);
    for(int j=0;j<n;j++){
        X[j]=.3*expm1(log(1+155/.3)*j/(n-1));
        assert(0<=X[j]&&X[j]<=156&&(!j||X[j]>X[j-1]+1e-6));
    }
    assert(X[0]==0);
    for(int hi=0;hi<2;hi++){
        auto& u=terminal[hi];u.resize(n);
        auto& a=raw[hi?1:2];
        for(int i=0;i<2;i++){
            double ell=i?1.2:.8;
            vector<double>x(a.size()),y(a.size());
            for(size_t k=0;k<a.size();k++){
                x[k]=a[k][0]*1e-15;
                double c=a[k][i+1]*1e-15;
                y[k]=hi?highR*x[k]+ell-(lowR*x[k]+ell-c)/m:
                        lowR*x[k]+ell-m*(highR*x[k]+ell-c);
                if(k)assert(x[k]-x[k-1]>1e-12);
            }
            // Terminal consumption is concave. A secant from 98 to 99
            // extends the upper bound to 156 without using scaled
            // monotonicity outside its certified asset interval.
            double edge=0;
            if(hi){
                auto value=[&](int id,int b){
                    auto& d=raw[id];
                    int q=1;while(d[q][0]<b*P)++q;
                    I C=lin(d[q-1][0],d[q][0],d[q-1][i+1],d[q][i+1],b*P,id==1);
                    return C*1e-15;
                };
                double U=highR*99+ell-(lowR*99+ell-value(1,99))/m+pad;
                double L=lowR*98+ell-m*(highR*98+ell-value(2,98))-pad;
                edge=U+57*(U-L);
            }
            size_t k=1;
            for(int j=0;j<n;j++){
                double b=min(99.,X[j]);
                while(x[k]<b)++k;
                double d=(y[k]-y[k-1])/(x[k]-x[k-1]);
                if(hi){
                    d=clamp(d,0.,1.1);
                    double f=0;
                    #pragma omp simd reduction(max:f)
                    for(size_t l=0;l<x.size();l++)f=max(f,y[l]-d*x[l]);
                    u[j][i]={max(f,edge-156*d)+d*X[j]+pad,d};
                }else u[j][i]={y[k-1]+d*(b-x[k-1])+.037*(X[j]-b)-pad,0};
            }
        }
    }
}
inline double cube_root(double z){
    double v=cbrt(z);
    assert(v>0&&abs(v*v*v-z)<=2e-14*z);
    return v;
}
template<bool hi>
void back(const Price& p,const Price& next,const vector<Both>& src,vector<Both>& dst,vector<Both>& H){
    double g=1/(.96*next.r[!hi]);
    for(int j=0;j<n;j++){
        auto a=src[j][0],b=src[j][1];
        assert(a.c>.5&&b.c>.5&&a.c<10&&b.c<10);
        if(hi)assert(a.d>=0&&b.d>=0&&a.d<1.2&&b.d<1.2);
        double l=1/(a.c*a.c*a.c),h=1/(b.c*b.c*b.c);
        double u=l*a.d/a.c,v=h*b.d/b.c;
        for(int i=0;i<2;i++){
            double w=i?.1:.9,s=1/(w*l+(1-w)*h);
            double y=cube_root(g*s);
            H[j][i].c=y+(hi?pad:-pad);
            if(hi){
                double d=y*s*(w*u+(1-w)*v);
                H[j][i].d=d/(1+d);
            }
        }
    }
    for(int i=0;i<2;i++){
        int k=0;
        double inc=p.w*(i?1.2:.8);
        for(int j=0;j<n;j++){
            double m=p.r[hi]*X[j]+inc+(hi?pad:-pad);
            while(k<n&&X[k]+H[k][i].c<m)++k;
            if(hi){
                double c=m,d=1;
                for(int q=max(0,k-1);q<=min(k,n-1);q++){
                    auto a=H[q][i];
                    double t=a.c+a.d*(m-X[q]-a.c);
                    if(t<c){c=t;d=a.d;}
                }
                dst[j][i]={c+pad,p.r[1]*d};
            }else{
                double c=m;
                if(k==n)c=H[k-1][i].c;
                else if(k){
                    double a=H[k-1][i].c,b=H[k][i].c;
                    assert(b>=a-2*pad);
                    c=a+(b-a)*((m-X[k-1]-a)/(X[k]-X[k-1]+(b-a)));
                }
                dst[j][i]={c-pad,0};
            }
        }
    }
}
struct Node{AP m;A a;};
struct Bin{AP m;A w;int count;};
struct Project{
    vector<Node> u;
    vector<Bin> tmp;
    Project():u(n),tmp(n){}
    template<bool up> void push(double x,I m,int i,int& k){
        assert(x>=0&&x<X[n-1]);
        while(k&&X[k]>x)--k;
        while(X[k+1]<x)++k;
        if(up){
            I hi=min(m,I((x-X[k])*double(m)/(X[k+1]-X[k])+m*2e-15)+1);
            tmp[k].m[i]+=m-hi;
            tmp[k+1].m[i]+=hi;
        }else{
            auto& a=tmp[k];a.m[i]+=m;a.w[i]+=x*double(m);a.count++;
        }
    }
    template<bool up,bool initial>
    double collect(){
        double total=0;
        AP carry={up?0:9,up?0:9},sum={0,0};
        for(int j=0;j<n;j++){
            auto& b=tmp[j];auto& v=u[j];
            if(!(b.m[0]|b.m[1])){v.m={0,0};continue;}
            for(int i=0;i<2;i++){
                I z=initial?10*b.m[i]:9*b.m[i]+b.m[1-i];
                I amount=z+carry[i];carry[i]=amount%10;
                v.m[i]=amount/10;sum[i]+=v.m[i];
                if(!v.m[i])continue;
                if(up)v.a[i]=X[j];
                else{
                    double w=initial?10*b.w[i]:9*b.w[i]+b.w[1-i];
                    v.a[i]=max(X[j],w/double(z)-(b.count+1)*5e-13);
                    assert(v.a[i]<=X[j+1]);
                }
                total+=double(v.m[i])*v.a[i];
            }
            b={};
        }
        assert(sum[0]==mass&&sum[1]==mass);
        return total/(2.*mass);
    }
    template<bool up> void initial(double s){
        auto& a=stat[up][up];
        for(int i=0;i<2;i++){
            int k=0;
            for(size_t j=0;j<a.m.size();j++){
                if(!a.m[j][i])continue;
                double x=max(0.,a.x[j][i]*1e-15*s+(up?pad:-pad));
                push<up>(x,a.m[j][i],i,k);
            }
        }
        collect<up,true>();
    }
    template<bool up> double step(const A* line,const Price& p){
        for(int i=0;i<2;i++){
            int k=0;
            double income=(i?1.2:.8)*p.w;
            for(int j=0;j<n;j++){
                auto m=u[j].m[i];
                if(!m)continue;
                double x=u[j].a[i];
                double c=up?line[j][i]:line[2*j][i]+(x-X[j])*line[2*j+1][i];
                double s=max(0.,p.r[up]*x+income-c+(up?pad:-pad));
                push<up>(s,m,i,k);
            }
        }
        return collect<up,false>();
    }
    I tail(bool up){
        Law a;
        a.x.resize(n);a.m.resize(n);
        for(int j=0;j<n;j++)for(int i=0;i<2;i++){
            if(u[j].m[i])assert(u[j].a[i]<156.);
            a.m[j][i]=u[j].m[i];a.x[j][i]=max(I(0),I(u[j].a[i]*P)+(up?1000:-1000));
        }
        Z total=0;
        auto& hi=up?a:stat[1][1];
        auto& lo=up?stat[0][0]:a;
        for(int i=0;i<2;i++){
            int j=hi.x.size()-1,k=lo.x.size()-1;
            I m=0;Z s=0,best=0;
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
        return divup(total,2*mass,true);
    }
};
template<bool up> double side(const vector<Price>& p,vector<A>& errors){
    auto src=terminal[!up];
    int stride=up?1:2;
    vector<Both> dst(n),h(n);
    vector<A> lines(n*T*stride);
    for(int t=T-1;t>=0;t--){
        back<!up>(p[t],p[t+1],src,dst,h);
        src.swap(dst);
        for(int j=0;j<n;j++){
            auto m=(n*t+j)*stride;
            lines[m]={src[j][0].c,src[j][1].c};
            if(!up)lines[m+1]={src[j][0].d,src[j][1].d};
        }
    }
    Project q;
    q.initial<up>(p[0].x+(up?1e-12:-1e-12));
    for(int t=0;t<T;t++){
        double z=q.step<up>(lines.data()+n*t*stride,p[t]);
        assert(z<6);
        errors[t][up]=z*((up?highR:lowR)-.92)/.5625-p[t+1].x+(up?1e-10:-1e-10);
    }
    return q.tail(up)*1e-15;
}
double verify(const vector<I>& v){
    vector<Price> p;for(auto z:v)p.push_back(price(z));
    p.push_back(price(0));
    p[0].r[0]-=2e-13;p[0].r[1]+=2e-13;
    vector<A> errs(T);
    double a=side<true>(p,errs),b=side<false>(p,errs);
    double tail=4.2*max(a,b),z=tail*tail;
    for(auto e:errs){
        assert(e[0]<=e[1]);
        z+=max(e[0]*e[0],e[1]*e[1]);
    }
    assert(16.*(highR-.92)/9/sqrt(1-cube_root(.96*.96*highR*highR))<4.19);
    return sqrt(z)+1e-12;
}
}
