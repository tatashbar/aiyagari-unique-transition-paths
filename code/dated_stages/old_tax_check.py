"""Independent check of log consumption comparison tables. Exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_right
import sys
if not __debug__: raise SystemExit('Enable assertions')
beta=Q('.96')
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import capital_bounds_check as wc
wc.root=Path(__file__).parent/'capital_bounds'
def check(path,tax):
    T=Q(tax,100)
    r1=r2=Q('1.039')
    w1=w2=1
    den=Q('.08')*(1-T)+Q('.039')
    demand=Q('.5625')*(1-T)/den
    extra=T*Q('.5625')*Q('.039')/den
    ell=[Q('.8')+extra,Q('1.2')+extra]
    print('tax',T,flush=True)
    table=[tuple(Q(int(x),10**10) for x in row.split()) for row in path.read_text().splitlines()]
    assert all(len(t)==7 for t in table)
    X,l,h,L,H,V,U=zip(*table)
    assert X[0]==0 and X[-1]==120 and all(a<b for a,b in zip(X,X[1:]))
    def field(i,a,b,c):
        return beta*c[0]*a*((9-8*i)*c[1]+(1+8*i)*b)-10*b*c[1]
    def value(f,t):
        assert t>=0
        if t>=120: return f[-1]+(t-120)*r1/25
        j=bisect_right(X,t)-1
        return f[j]+(f[j+1]-f[j])*(t-X[j])/(X[j+1]-X[j])
    count=0
    for i,y in enumerate(ell):
        assert all(0<a<=b for a,b in zip((l,h)[i],(L,H)[i]))
        for x,c in zip(X,(l,h)[i]):
            s=r1*x+w1*y-c
            assert s>=0 and field(i,c,value(l,s),(r1,value(h,s)))<=0
        g=(V,U)[i]
        assert all(a<=b for a,b in zip(g,g[1:]))
        sav=[r1*x+y-c for x,c in zip(X,(l,h)[i])]
        assert min(sav)>=0 and max(sav)<=120
        for j,(a,b) in enumerate(zip(sav,sav[1:])):
            cuts=[Q(0),Q(1)]
            if a!=b:
                cuts+=[(u-a)/(b-a) for u in X[bisect_right(X,min(a,b)):bisect_right(X,max(a,b))] if min(a,b)<u<max(a,b)]
            for t in cuts:
                u=a+(b-a)*t
                b0=X[j]+(X[j+1]-X[j])*t
                now=g[j]+(g[j+1]-g[j])*t
                assert b0+((9-8*i)*value(V,u)+(1+8*i)*value(U,u))/10-now<Q({10:'2.243',20:'2.197',36:'2.111'}[tax])<demand,(i,j,t)
        f=(L,H)[i]
        s=[r2*x+w2*y-c for x,c in zip(X,f)]
        assert max(s)<=120
        for j,(a,b) in enumerate(zip(s,s[1:])):
            if max(a,b)<0: continue
            cuts=[Q(0),Q(1)]
            if a!=b:
                cuts+= [(u-a)/(b-a) for u in X[bisect_right(X,min(a,b)):bisect_right(X,max(a,b))] if min(a,b)<u<max(a,b)]
            cuts.sort()
            def at(t):
                u=a+(b-a)*t
                c=f[j]+(f[j+1]-f[j])*t
                return field(i,c,value(L,u),(r2,value(H,u)))
            for left,right in zip(cuts,cuts[1:]):
                if a+(b-a)*(left+right)/2<0:
                    if a==0: assert at(0)>=0
                    if b==0: assert at(1)>=0
                    continue
                A0=at(left)
                A1=at(right)
                M=at((left+right)/2)
                C=2*(A1+A0-2*M)
                B=A1-A0-C
                assert A0>=0 and A1>=0,(i,j,a,b,A0,A1)
                if -2*C<B<0: assert 4*A0*C>=B*B
                count+=1
    print('lower endpoint inequalities',2*len(X),'upper polynomial pieces',count,flush=True)

    if tax>20:return
    ratio=wc.m/(Q('.08')+Q(1,24)/(1-T))
    assert ratio**9>Q('.94')**16 and ratio**25>Q('.87')**16
    assert (wc.m/(Q('.08')+Q('.039')/(1-T)))**25<Q('1.101')**16
    saves=[]
    for i,y in enumerate(ell):
        tr=[]
        for j in range(wc.end+1):
            x=Q(j,2500)
            s=r1*x+y-value((L,H)[i],x)
            tr.append(max(0,min(wc.end,int(s*2500))))
        saves.append(tr)
    law=wc.initial
    for _ in range(60):
        moved=[{},{}]
        for i in wc.labels:
            for j,n in law[i].items():
                k=saves[i][j]
                for z in wc.labels: moved[z][k]=moved[z].get(k,0)+n*(9 if i==z else 1)
        law=moved
    C=[]
    for t in law:
        row=[0]*(wc.end+1)
        for j,n in t.items(): row[j*94//100]+=n
        for j in range(wc.end): row[j+1]+=row[j]
        assert row[-1]==10**60
        C.append(row)
    for Z in (Q('1.22'),Q('1.17')):
        policy=wc.cap_policy(Z)
        bounds=[None]*61
        trials=wc.rows('forced',Z,Q)
        for row in trials:
            law=wc.initial
            for i in reversed(range(1,61)):
                wc.dominance(C,law)
                law=wc.advance(law,bounds[i],policy) if bounds[i] else wc.initial
            for j,x in enumerate(row,1): bounds[j]=max(x,bounds[j] or 0)
        print('CDF comparisons passed',Z,120*len(trials),flush=True)
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'old_tax'
    for tax in map(int,sys.argv[2:] or ('10','20','36')):
        check(root/f't{tax}.txt',tax)
