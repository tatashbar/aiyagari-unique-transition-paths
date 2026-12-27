constexpr int M=160000;
constexpr I halfmass=50000000000000000LL;
using Law=vector<array<I,4>>;
struct Map{
    vector<array<int,4>> first;
    int overflow=M+1;
    Map(const Tab& d,int t):first(M+1){
        auto& u=prices[t+1];
        double e=double(u.e)/P;
        for(int j=0;j<4;j++){
            int k=0,firstnew=0;
            bool hi=j>=2;
            double ell=j%2?1.2:.8;
            for(int a=0;a<=M;a++){
                auto m=[&](int l){return u.r[l][hi]*(a/1000.)+ell*u.w[l][hi];};
                I x=hi?I(max(m(0),m(1)))+11:I(min(m(0),m(1))-.60*e*e*P)-10;
                double c=d.eval(x,(j+2)%4,k);
                I s=hi?x-I(c)+31:x-I(c)-31;
                int y=int((max(I(0),s)+(hi?P/1000-1:0))/(P/1000));
                if(t<0)y=min(y,110000);
                if(hi&&y>M){overflow=min(overflow,a);}
                // Running maxima are harmless by monotonicity of actual saving.
                while(firstnew<=min(y,M))first[firstnew++][j]=a;
            }
            while(firstnew<=M)first[firstnew++][j]=M+1;
        }
    }
    void apply(const Law& q,Law& out,const Law* ref=nullptr)const{
        assert(q[overflow][2]==0&&q[overflow][3]==0);
        for(int a=0;a<=M;a++){
            const auto& k=first[a];
            auto& z=out[a];
            I l=q[k[0]][0],h=q[k[1]][1];
            z[0]=(9*l+h)/10;
            z[1]=(l+9*h)/10;
            l=q[k[2]][2];h=q[k[3]][3];
            z[2]=(9*l+h+9)/10;
            z[3]=(l+9*h+9)/10;
            if(ref){
                auto& w=(*ref)[a];
                for(int j=0;j<4;j++)z[j]=j<2?min(z[j],w[j]):max(z[j],w[j]);
            }
        }
    }
};
void verifyLaw(int t,const Law& q,const string& dir){
    ifstream in(dir+"/q"+to_string(t)+".txt");
    assert(in);I least=halfmass;
    array<I,4> prev={halfmass,halfmass,halfmass,halfmass};
    for(int a=0;a<=M;a+=10){
        I x;in>>x;assert(in&&x==a*1000000LL);
        for(int j=0;j<4;j++){
            I b;in>>b;assert(in&&0<=b&&b<=prev[j]);prev[j]=b;
            assert(a||b==halfmass);
            I slack=(q[a][j]-b)*(j<2?1:-1);
            least=min(least,slack);
            if(slack<0){cerr<<"gap "<<t<<" "<<a<<" "<<j<<" "<<q[a][j]<<" "<<b<<endl;abort();}
        }
    }
    cout<<"law "<<t<<" minimum gap "<<least<<endl;
}
void laws(const vector<Tab>& all,const string& dir){
    Law q(M+2),tmp(M+2),ref(M+2),ag(M+2);
    auto initial=[&](int maxb){
        for(int a=0;a<=M;a++)for(int j=0;j<4;j++)q[a][j]=(j<2?a==0:a<=maxb)?halfmass:0;
    };
    p=.038;initial(110000);
    Map station(all[0],-1);
    for(int n=0;n<2300;n++){station.apply(q,tmp);q.swap(tmp);}
    verifyLaw(-1,q,dir);p=slope;
    for(int a=0;a<=M;a++)for(int j=0;j<4;j++){
        int k=(j<2?s0:s1),z=(1000*a+k-1)/k; if(j>=2&&a)z=1+1000*(a-1)/s1;
        tmp[a][j]=q[min(z,M+1)][j];
    }
    q.swap(tmp);
    int start=0;
    for(int t=0;t<96;t++){if(t==64)p=.038;
        if(t==start)ag=q;
        else for(int a=0;a<=M;a++)for(int j=0;j<4;j++)
            ag[a][j]=j<2?min(ag[a][j],q[a][j]):max(ag[a][j],q[a][j]);
        if(t==3||t==7||t==15||t==31||t==63){
            verifyLaw(start,ag,dir);start=t+1;
        }
        Map m(all[t+1],t);
        m.apply(q,tmp);q.swap(tmp);
    }
    ref=q;
    initial(M);
    Map last(all[97],96);
    for(int n=0;n<2300;n++){last.apply(q,tmp,&ref);q.swap(tmp);}
    for(int a=0;a<=M;a++)for(int j=0;j<4;j++)ag[a][j]=j<2?min(ag[a][j],q[a][j]):max(ag[a][j],q[a][j]); verifyLaw(64,ag,dir);
}
