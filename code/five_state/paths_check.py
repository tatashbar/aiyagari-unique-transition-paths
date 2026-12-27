"""Independent discounted-budget check for the new five-state transitions.
All interval endpoints are integers in units 10^-40. Centers are proposals.
Run from any directory using Python >=3.11 with assertions.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
from math import isqrt
import json
if not __debug__: raise ValueError("Enable assertions")
N=10**40

class I:
    __slots__=('lo','hi')
    def __init__(self,a,b):
        assert a<=b
        self.lo,self.hi=a,b
    def __neg__(x): return I(-x.hi,-x.lo)
    def __add__(x,y):
        y=iv(y)
        return I(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return (-x)+y
    def __mul__(x,y):
        y=iv(y)
        a=(x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi)
        return I(min(a)//N,-(-max(a)//N))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=iv(y)
        assert y.lo>0
        return I(x.lo*N//(y.hi if x.lo>=0 else y.lo),-((-x.hi*N)//(y.lo if x.hi>=0 else y.hi)))
    def __rtruediv__(x,y): return iv(y)/x
    def mag(x):return F(max(abs(x.lo),abs(x.hi)),N)
    def confine(x,a,b):assert F(a)*N<x.lo<=x.hi<F(b)*N,x.report()
    def report(x):return (x.lo//10**29,-(-x.hi//10**29))

def iv(x,rad=0):
    if isinstance(x,I):return x
    return I((F(x)-rad)*N//1,-(-(F(x)+rad)*N//1))

class D:
    """A scalar interval and its derivative."""
    def __init__(self,x,v=0):self.x,self.v=iv(x),iv(v)
    def __add__(x,y):return D(x.x+y.x,x.v+y.v)
    def __sub__(x,y):return D(x.x-y.x,x.v-y.v)
    def __mul__(x,y):return D(x.x*y.x,x.v*y.x+x.x*y.v)
    def __truediv__(x,y):
        return D(x.x/y.x,(x.v*y.x-x.x*y.v)/(y.x*y.x))

def binomial(x,p):
    t=x.x-1
    assert abs(p)<=1 and t.mag()<=F(1,8)
    # |binom(p,k)| <= 1. Truncate at k=47 and add one quantum.
    assert F(1,8)**48*F(8,7)<1/F(N)
    w=iv(1)
    for k in range(47,0,-1):
        w=1+w*t*((p+1-k)/k)
    w=w+I(-1,1)
    return D(w,p*w*x.v/x.x)

def root(x):
    assert x.x.lo>0
    g=I(isqrt(N*x.x.lo),isqrt(N*x.x.hi)+1)
    return D(g,x.v/(2*g))

beta=F(21,50)
g=F(147,1000)
r=g*g/beta
d=F(28137,10**6)
asset=[0,F(1,100),F(1,250),F(199,200)*g*beta,0]
income=[g**i-r*asset[i]+asset[i+1] for i in range(4)]
S=sum(asset)
m=F(2,9)
Ybar=m*sum(income)+F(3,4)/9
K=m*S
alpha=(r-d)*K/(Ybar+(r-d)*K)
assert 0<alpha<F(1,2)
data=json.loads(Path(__file__).with_name('centers.json').read_text())
z=list(map(F,data['cycle']))
M=[list(map(F,row)) for row in data['inverse']]
assert len(z)==2 and M[0][0]*M[1][1]!=M[0][1]*M[1][0]
rad=F(1,10**18)
iv(z[0],rad).confine('1.033','1.034')
iv(z[1],rad).confine('.967','.968')
epsilon=F(1,10**8)
def verify(case=None,phase=0):
    period=case is None
    initial=[] if period else list(map(F,data[str(case)][phase]))
    L=len(initial)
    # The exponent of the reciprocal productivity adjustment is split
    # to stay in [-1,1] for the binomial estimate.
    scale=F(1001,1000) if case=='small' else 1+F(case,100) if isinstance(case,int) else 1
    h=binomial(D(scale),-alpha/(1-alpha)).x/scale
    if not period:assert (h-initial[0]).mag()<F(1,10**24)
    transfer=[F(t,10**6) for t in (-1000,1026,-26,0)] if case=='transfer' else [0]*4
    assert sum(transfer)==0
    @cache
    def price(t,k):
        full=k is not None
        if period:
            x=D(iv(z[t%2],rad if full else 0),int(k==t%2))
        elif t==0:x=D(h)
        else:
            pad=epsilon/2**min(t,L) if full else 0
            a=iv(initial[t],pad) if t<L else iv(z[(t+phase)%2],rad+pad)
            x=D(a,int(t==k))
        w=binomial(x,alpha)
        R=D(d)+D(r-d)*w/x
        G=root(D(beta)*R)
        G.x.confine(0,'.16')
        (F(3,4)*w.x).confine('.7','.8')
        return x,w,R,G
    @cache
    def spell(start,k):
        first=max(0,-start)
        b=D(0 if period else h*asset[first])
        pv,ann=D(0),D(0)
        growth,discount=D(1),D(1)
        rows=[]
        for i in range(first,4):
            t=start+i
            x,w,R,G=price(t,k)
            if i==first:pv=b*R
            else:
                growth=growth*G
                discount=discount/R
            y=D(income[i])*w+D(transfer[i] if t==0 else 0)
            pv=pv+discount*y
            ann=ann+discount*growth
            rows.append((R,y,growth))
        c=pv/ann
        if first==0:c.x.confine('.8','1.2')
        save,cons=[],[]
        for i,(R,y,growth) in enumerate(rows):
            flow=c*growth
            b=b*R+y-flow
            flow.x.confine(0,2)
            cons.append(flow.x)
            if i<len(rows)-1:
                save.append(b)
                b.x.confine('.001','.1')
            else:
                flow.x.confine(0,'.02')
                assert b.x.lo<=0<=b.x.hi
        return save,cons
    def row(t,k):
        e=D(-S)*price(t,k)[0]
        for start in range(t-3,t):
            e=e+spell(start,k)[0][t-1-max(start,0)]
        return e
    if period:
        center=[row(t,None).x for t in (4,5)]
        J=[[row(t,k).v for k in (0,1)] for t in (4,5)]
        ratio=max(sum(m*x for m,x in zip(mrow,center)).mag()/rad for mrow in M)
        lip=max(sum((int(i==j)-sum(M[i][k]*J[k][j] for k in (0,1))).mag() for j in (0,1)) for i in (0,1))
        print("cycle: ratio/lip ceilings in ppm",int(10**6*ratio)+1,int(10**6*lip)+1)
        assert ratio<F('.01') and lip<F('.01')
        return
    assert L==14
    ratio=max(2*row(t,None).x.mag()*2**t/epsilon for t in range(1,L+3))
    lip=max(sum((int(k==t)+2*row(t,k).v).mag()*F(2)**(t-k)
                for k in range(max(t-3,1),t+3)) for t in range(1,L+5))
    print(case,'AB'[phase],"ratio/lip ceilings in ppm",int(10**6*ratio)+1,int(10**6*lip)+1)
    assert ratio<F('.02') and lip<F('.98')
    price(1,1)[0].x.confine(*[('.966','.967'),('1.033','1.035')][phase])
    def loss(t):
        v=[spell(t-i,-1)[1][min(t,i)] for i in range(4)]
        return sum(m/x for x in v)+F(1,9)/(F(3,4)*price(t,-1)[1].x)
    # Enclose the infinite tail using both parities with a common width.
    t=L+3
    total=(loss(t)+beta*loss(t+1))/(1-beta**2)
    for k in reversed(range(t)):total=loss(k)+beta*total
    print('scaled loss',total.report())
    return total

def main():
    print("Losses and percent bounds in units 10^-11")
    verify()
    results={}
    ranges={'base':('.447965','.447967'), 'transfer':('.448519','.448521'),
            'small':('.447845','.447847'), 1:('.446775','.446777'),
            5:('.442180','.442182'),10:('.436785','.436787')}
    for case in ranges:
        low,high=results[case]=[verify(case,k) for k in (0,1)]
        gain=100*(high/low-1)
        print('B to A, percent',gain.report())
        gain.confine(*ranges[case])
    for k in (0,1):
        effect=100*(results['base'][k]/results['transfer'][k]-1)
        print('transfer','AB'[k],'percent',effect.report())
        effect.confine(*[('.0002840','.0002852'),('-.0002673','-.0002661')][k])
    Lstar=(m*sum(g**(-i) for i in range(4))+F(4,27))/(1-beta)
    h=binomial(D(F(1001,1000)),-alpha/(1-alpha)).x/F(1001,1000)
    for k in (0,1):
        effect=100*(Lstar/(h*results['small'][k])-1)
        print('TFP +0.1% vs stationary','AB'[k],'percent',effect.report())
        effect.confine(*[('.298093','.298095'),('-.149086','-.149084')][k])
    print('PASS')
if __name__=='__main__':main()
