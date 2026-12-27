"""Independent check of log consumption comparison tables. Exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_right
import sys
if not __debug__: raise SystemExit('Enable assertions')
beta=Q('.96')
ell=[Q('.8'),Q('1.2')]
r1,w1,r2,w2=map(Q,('1.04182','.99384','1.031','1.046'))
def check(path,stage=55):
    global r2,w2
    xmax=Q("1.133")
    if stage==61: xmax,r2,w2=map(Q,("1.202","1.0269","1.069"))
    if stage==62: xmax,r2,w2=map(Q,("1.153","1.0299","1.053"))
    assert (r1-Q('.92'))**25*Q('.983')**16>Q('.12049')**25
    assert (r2-Q('.92'))**25*xmax**16<Q('.12044')**25
    assert w1**25<Q('.983')**9 and xmax**9<w2**25
    assert Q(".96")/Q(".99")*(Q(".96")*r1)**3<1
    assert (Q("1.048")*Q(".12049")/Q(".12044")/Q('1.5'))**25*(xmax/Q(".983"))**41<1
    assert Q(".9996")**16*(Q(".12044")*600/73)**25>Q(".983")**16
    assert Q("1.15")**16*(Q(".12049")*600/73)**25<Q("1.133")**16
    table=[tuple(Q(int(x),10**10) for x in row.split()) for row in path.read_text().splitlines()]
    assert all(len(t)==5 for t in table)
    X,l,h,L,H=zip(*table)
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

if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/"moving_paths"/"box.txt",int(sys.argv[2]) if len(sys.argv)>2 else 55)
