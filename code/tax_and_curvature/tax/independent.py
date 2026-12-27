"""Independent check of log consumption comparison tables. Exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_right
import sys
if not __debug__: raise SystemExit('Enable assertions')
beta=Q('.96')
ell=[Q('.8'),Q('1.2')]
r1,r2=map(Q,('1.041667','1.029147'))
def check(path):
    mu=Q(341,3000)
    S=Q(6075,1364)
    assert mu*S==Q(".50625")
    assert (r2-Q(".928"))**25*Q("1.15")**16<mu**25 and r1>1/beta
    Y1=list(map(Q,(".820619","1.220619")))
    Y2=list(map(Q,(".871580","1.298715")))
    for i in range(2):
        f=ell[i]+Q(".05625")
        assert f-Q(".008")*S>Y1[i]
        assert f**25*Q("1.15")**9<(Y2[i]+Q(".008")*S*Q("1.15"))**25
        assert f*Q(".36")/Q("1.15")>Q(".008")*S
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
            s=r1*x+Y1[i]-c
            assert s>=0 and field(i,c,value(l,s),(r1,value(h,s)))<=0
        f=(L,H)[i]
        s=[r2*x+Y2[i]-c for x,c in zip(X,f)]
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
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/"box.txt")
