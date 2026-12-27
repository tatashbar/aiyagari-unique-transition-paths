// Compile separately from the proposal generator. Only use the verified
// stationary interpolation and distribution checks from aim3.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main center_single
#define receive single_receive
#include "center_b.cpp"
#undef receive
#undef main
#pragma GCC diagnostic pop
void receive(int id,int t,const Data& raw){assert(t==-1&&id<4);single_receive(id,t,raw);}
namespace check {
const double r0=1.0390110223,r1=1.0390110235;
constexpr double eps=2e-11;
struct Pr{double x,w,R[2];};
Pr price(I dev){
    assert(dev>=-200000000000LL&&dev<=200000000000LL);
    double v=dev*1e-12,x=1+v,w=1,h=1;
    // Omitted binomial terms <= .20^27/.80
    for(int i=1;i<=26;i++){h*=v*(1.36-i)/i;w+=h;}
    return {x,w,{.92+(r0-.92)*w/x-2e-14,.92+(r1-.92)*w/x+2e-14}};
}
struct D{double c,d;};
using B=array<D,2>;
using A=array<double,2>;
vector<double> X;
int n;
// For upper consumption D stores the value and slope of a global
// supporting affine majorant at the grid asset. For lower consumption
// only its value is used.
template<bool upper>
void back(const Pr& p,const Pr& pp,const vector<B>& src,vector<B>& out,vector<B>& h){
    double g=1/sqrt(.96*pp.R[!upper]);
    for(int j=0;j<n;j++){
        auto l=src[j][0],u=src[j][1];
        assert(l.c>.5&&u.c>.5&&l.c<10&&u.c<10);
        if(upper)assert(l.d>=0&&l.d<1.2&&u.d>=0&&u.d<1.2);
        double a=1/(l.c*l.c),b=1/(u.c*u.c);
        double d=a*l.d/l.c,e=b*u.d/u.c;
        for(int i=0;i<2;i++){
            double w=i?.1:.9, k=1/(w*a+(1-w)*b);
            double y=g*sqrt(k);
            h[j][i].c=y+(upper?eps:-eps);
            if(upper){
                double z=y*k*(w*d+(1-w)*e);
                h[j][i].d=z/(1+z);
            }
        }
    }
    for(int i=0;i<2;i++){
        double ell=i?1.2:.8;
        int k=0;
        for(int j=0;j<n;j++){
            double m=p.R[upper]*X[j]+ell*p.w+(upper?eps:-eps);
            while(k<n&&X[k]+h[k][i].c<m)++k;
            if(upper){
                double c=m,d=1;
                for(int q=max(0,k-1);q<=min(k,n-1);q++){
                    auto line=h[q][i];
                    double z=line.c+line.d*(m-X[q]-line.c);
                    if(z<c){c=z;d=line.d;}
                }
                out[j][i]={c+eps,d*p.R[1]};
            }else{
                double c=m;
                if(k==n)c=h[k-1][i].c;
                else if(k){
                    double a=h[k-1][i].c,b=h[k][i].c;
                    assert(b>=a-2*eps);
                    c=a+(b-a)*((m-X[k-1]-a)/(X[k]-X[k-1]+(b-a)));
                }
                out[j][i]={c-eps,0};
            }
        }
    }
}
vector<B> terminal[2];
void setup(int scale){
    n=scale;
    X.resize(n);
    for(int j=0;j<n;j++)X[j]=.3*expm1(log(1+145/.3)*j/(n-1));
    for(int j=0;j<n;j++)assert(X[j]>=0&&X[j]<146&&(!j||X[j]-X[j-1]>1e-6));
    for(int upper=0;upper<2;upper++){
        auto& u=terminal[upper];u.resize(n);
        vector<B> tmp(n),h(n);
        for(int i=0;i<2;i++){
            auto& raw=stationary[upper?1:2];
            vector<D> hull;
            for(auto a:raw){
                D b{a[0]*1e-16,a[1+i]*1e-16+(upper?1:-1)*(r1-r0)*a[0]*1e-16};
                while(upper&&hull.size()>=2){
                    D l=hull[hull.size()-2],r=hull.back();
                    if((r.d-l.d)*(b.c-r.c)>(b.d-r.d)*(r.c-l.c))break;
                    hull.pop_back();
                }
                hull.push_back(b);
            }
            assert(raw.back()[0]>=146*P);
            for(size_t k=1;k<raw.size();k++){
                auto a=raw[k-1],b=raw[k];
                assert(b[0]-a[0]>=10000);
                assert(b[i+1]-a[i+1]<=2*(b[0]-a[0]));
            }
            size_t k=1;
            for(int j=0;j<n;j++){
                while(hull[k].c<X[j])++k;
                auto a=hull[k-1],b=hull[k];
                double slope=(b.d-a.d)/(b.c-a.c),c=a.d+slope*(X[j]-a.c);
                u[j][i]={c+(upper?1:-1)*eps,slope};
            }
            // For the upper comparison raise intercepts to support every
            // raw knot globally. The minimum of the lines is concave.
            if(upper){
                vector<double> x(raw.size()),y(raw.size());
                for(size_t k=0;k<raw.size();k++){
                    x[k]=raw[k][0]*1e-16;
                    y[k]=raw[k][i+1]*1e-16+(r1-r0)*x[k];
                }
                for(int j=0;j<n;j++){
                    double d=min(1.1,max(0.,u[j][i].d)),intercept=0;
                    #pragma omp simd reduction(max:intercept)
                    for(size_t k=0;k<x.size();k++)
                        intercept=max(intercept,y[k]-d*x[k]);
                    u[j][i]={intercept+d*X[j]+eps,d};
                }
            }
        }
    }
}
}
namespace check {
using mass2=array<I,2>;
struct Node{mass2 m; A a;};
struct Bin{mass2 m; A w; int count;};
struct Project{
    vector<Node> u;
    vector<Bin> tmp;
    Project():u(n),tmp(n){}
    template<bool up> void push(double x,I m,int i,int& k){
        if(!(x>=0&&x<X[n-1])){cerr<<"asset "<<x<<" mass "<<m<<endl;abort();}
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
        mass2 carry={up?0:9,up?0:9},sum={0,0};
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
                double x=max(0.,a.x[j][i]*1e-16*s+(up?eps:-eps));
                push<up>(x,a.m[j][i],i,k);
            }
        }
        collect<up,true>();
    }
    template<bool up> double step(const A* line,const Pr& p){
        for(int i=0;i<2;i++){
            int k=0;
            double income=(i?1.2:.8)*p.w;
            for(int j=0;j<n;j++){
                auto m=u[j].m[i];
                if(!m)continue;
                double x=u[j].a[i];
                double c=up?line[j][i]:line[2*j][i]+(x-X[j])*line[2*j+1][i];
                double s=max(0.,p.R[up]*x+income-c+(up?eps:-eps));
                push<up>(s,m,i,k);
            }
        }
        return collect<up,false>();
    }
    I tail(bool up){
        Law a;
        a.x.resize(n);a.m.resize(n);
        for(int j=0;j<n;j++)for(int i=0;i<2;i++){
            a.m[j][i]=u[j].m[i];a.x[j][i]=max(I(0),I(u[j].a[i]*P)+(up?10000:-10000));
        }
        // Coordinate rounding is monotone, preserving the order within labels.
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
        return over(total,2*mass,true);
    }
};
template<bool up> double side(const vector<Pr>& p,vector<A>& errors){
    auto src=terminal[!up];
    int stride=up?1:2;
    vector<B> dst(n),h(n);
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
        assert(z<7);
        errors[t][up]=z*((up?r1:r0)-.92)/.5625-p[t+1].x+(up?1e-10:-1e-10);
    }
    return q.tail(up)*1e-16;
}
double verify(const vector<I>& v){
    vector<Pr> p;
    for(auto z:v)p.push_back(price(z));
    p.push_back(price(0));
    p[0].R[0]-=2e-13;p[0].R[1]+=2e-13;
    vector<A> errs(T);
    double a=side<true>(p,errs);
    double b=side<false>(p,errs);
    double tail=4.4*max(a,b);
    double z=tail*tail;
    for(auto e:errs){
        assert(e[0]<=e[1]);
        z+=max(e[0]*e[0],e[1]*e[1]);
    }
    assert(16.*(r1-.92)/9/sqrt(1-.96*r1)<4.39);
    return sqrt(z)+1e-12;
}
}
int main(int argc,char**argv){
    T=900;
    vector<vector<I>> mesh;
    ifstream f(argv[1]);
    I x;while(f>>x){vector<I> v(T);v[0]=x;for(int i=1;i<T;i++)f>>v[i];assert(f);mesh.push_back(v);}
    setup(13500);witness(-1);assert(calls==4);
    for(auto& a:workers)a.join();
    for(auto& a:reports)cout<<a<<endl;
    int jobs=argc>2?stoi(argv[2]):4;
    assert(1<=jobs&&jobs<=12);
    check::setup(10240);
    vector<int> ix;
    for(int k=3;k<argc;k++)ix.push_back(stoi(argv[k]));
    if(ix.empty())for(int j=0;j<(int)mesh.size();j++)ix.push_back(j);
    assert(ix.size());
    atomic<size_t> next{0};
    vector<I> results(ix.size());
    mutex printgate;
    auto run=[&](){
        while(true){
            auto k=next.fetch_add(1);
            if(k>=ix.size())return;
            auto z=check::verify(mesh.at(ix[k]));
            assert(z>=0&&z<.001);
            results[k]=I(ceil(1e12*z)); lock_guard<mutex> hold(printgate); cerr<<"processed row "<<k<<" "<<results[k]<<endl;
        }
    };
    vector<thread> pool;
    for(int i=0;i<jobs;i++)pool.emplace_back(run);
    for(auto& a:pool)a.join();
    for(size_t k=0;k<ix.size();k++)
        cout<<"row "<<ix[k]<<" s "<<1000000000000LL+mesh[ix[k]][0]<<" residual "<<results[k]<<endl;
    I bound=*max_element(results.begin(),results.end());
    cout<<"maximum in 1e-12 units "<<bound<<endl;
    assert(bound<=200000000);
}
