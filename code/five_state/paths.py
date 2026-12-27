"""Infinite transitions, terminal budgets and their explicit derivatives.
The proposals in centers.json are untrusted. Python 3.11+, standard library.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
from pathlib import Path
import json
if not __debug__: raise RuntimeError("Assertions required")
N=10**38
class Box:
    __slots__=('l','u')
    def __init__(self,l,u):
        assert l<=u
        self.l,self.u=l,u
    def __neg__(x):return Box(-x.u,-x.l)
    def __add__(x,y):
        y=q(y)
        return Box(x.l+y.l,x.u+y.u)
    __radd__=__add__
    def __sub__(x,y):return x+-q(y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        y=q(y)
        w=[a*b for a in [x.l,x.u] for b in [y.l,y.u]]
        return Box(min(w)//N,-(-max(w)//N))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=q(y)
        assert y.l>0
        return x*Box(N*N//y.u,-(-N*N//y.l))
    def __rtruediv__(x,y):return q(y)/x
    def mag(x):return F(max(abs(x.l),abs(x.u)),N)
    def check(x,l,u):
        assert N*F(l)<x.l<=x.u<N*F(u),x.range()
    def range(x,n=10):
        z=10**n
        return '[%d,%d] / 10^%d'%(x.l*z//N,-(-x.u*z//N),n)
def q(x):
    if isinstance(x,Box):return x
    v=F(x)*N
    return Box(v//1,-(-v//1))
def band(x,e):return Box(q(x-e).l,q(x+e).u)
def power(x,a):
    z=(x-1)/(x+1)
    assert z.mag()<F(1,10) and 3*F(1,10)**41<F(1,N)
    s=q(0)
    for i in range(19,-1,-1):s=F(1,2*i+1)+s*z*z
    t=a*(2*z*s+Box(-1,1))
    assert t.mag()<F(1,4) and 2*F(1,4)**27/factorial(27)<F(1,N)
    v=q(1)
    for j in range(26,0,-1):v=1+t*v/j
    return v+Box(-1,1)
B,G,d=map(F,['.42','.147','.028137'])
r=G*G/B
A=[0,F('.01'),F('.004'),F('.995')*B*G,0]
S=sum(A)
Y=[G**i+A[i+1]-r*A[i] for i in range(4)]
T=(r-d)*S
alpha=T/(T+sum(Y)+F('.375'))
P=json.loads(Path(__file__).with_name("centers.json").read_text())
C=list(map(F,P['cycle']))
M=[list(map(F,row)) for row in P['inverse']]
assert M[0][0]*M[1][1]!=M[0][1]*M[1][0]
cr=F(1,10**18)
eps=F(1,10**8)
def verify(case=None,mode=0):
    cyc=case is None
    prefix=[] if cyc else list(map(F,P[case][mode]))
    n=len(prefix)
    tax=list(map(F,['-.001','.001026','-.000026','0'])) if case=='transfer' else [0]*4
    assert sum(tax)==0
    h=power(q(1)+F(int(case),100),1/(alpha-1)) if case and case.isdigit() else q(1)
    if case=="small":h=power(q("1.001"),1/(alpha-1))
    if not cyc:assert (h-prefix[0]).mag()<F(1,10**25)
    @lru_cache(None)
    def price(t,wide):
        if t==0 and not cyc:x=h
        elif t<n:x=band(prefix[t],eps/2**t if wide else 0)
        else:
            width=(cr if wide or not cyc else 0)
            if wide and not cyc:width+=eps/2**n
            x=band(C[(t+mode)%2],width)
        x.check('.9','1.04')
        w=power(x,alpha)
        R=d+(r-d)*w/x
        z=B*R
        g=Box(isqrt(z.l*N),isqrt(z.u*N)+1)
        w.check('.99','1.01'); g.check('0','.16')
        return x,w,R,g,alpha*w/x,(alpha-1)*(R-d)/x
    @lru_cache(None)
    def block(start,wide):
        j=max(0,-start)
        U=A[j]*h;V=q(0);H=q(1)
        rows=[]
        for i in range(j,4):
            t=start+i
            x,w,R,g,dw,dr=price(t,wide)
            if i>j:H=H*g
            U=R*U+Y[i]*w+(tax[i] if t==0 else 0)
            V=R*V+H
            rows.append((U,V,H))
        c=U/V
        if j==0:c.check('.8','1.2')
        (c*H).check(0,'.02')
        assets=[A[j]*h]+[u-v*c for u,v,_ in rows[:-1]]
        for a in assets[1:]:a.check('.001','.1')
        flows=[h0*c for _,_,h0 in rows]
        for u in flows:u.check(0,2)
        return assets,flows,rows
    @lru_cache(None)
    def delta(start,k):
        assets,flows,rows=block(start,True)
        b=q(0);l=q(0);partial=[]
        for i,(a,u) in enumerate(zip(assets,flows)):
            t=max(0,start)+i
            x,w,R,g,dw,dr=price(t,True)
            b=R*b
            if k==t:
                b+=dr*a+dw*Y[t-start]
                if i:l+=dr/(2*R)
            b-=l*u
            partial.append(b)
        dc=b/rows[-1][1]
        return [q(0)]+[z-v*dc for z,(_,v,_) in zip(partial,rows)]
    def residual(t):
        return sum(block(s,False)[0][t-max(s,0)] for s in range(t-3,t))-S*price(t,False)[0]
    def jac(t,k):
        return sum(delta(s,k)[t-max(s,0)] for s in range(t-3,t))-S*(k==t)
    if cyc:
        band(C[0],cr).check('1.033','1.034')
        band(C[1],cr).check('.967','.968')
        E=[residual(t) for t in [4,5]]
        J=[[sum(jac(t,k) for k in range(t-3,t+3) if k%2==j) for j in range(2)] for t in [4,5]]
        for i in range(2):
            shift=sum(M[i][j]*E[j] for j in range(2)).mag()/cr
            lip=sum((int(i==k)-sum(M[i][j]*J[j][k] for j in range(2))).mag() for k in range(2))
            print('cycle ppm ceilings',int(shift*10**6)+1,int(lip*10**6)+1)
            assert shift<F(1,100) and lip<F(1,100)
        return
    assert n==14
    shift=2*max(residual(t).mag()*2**t/eps for t in range(1,n+3))
    lip=max(sum((int(t==k)+2*jac(t,k)).mag()*F(2)**(t-k)
                for k in range(max(1,t-3),t+3)) for t in range(1,n+5))
    print(case,'AB'[mode],'ppm ceilings',int(shift*10**6)+1,int(lip*10**6)+1)
    assert shift<F(1,100) and lip<F(98,100)
    price(1,True)[0].check(*([('.966','.967'),('1.033','1.035')][mode]))
    def loss(t):
        z=F(3,4)*price(t,True)[1]
        z.check('.7','.8')
        return (sum(2/block(t-j,True)[1][min(t,j)] for j in range(4))+1/z)/9
    t=n+3
    L=sum(B**i*loss(i) for i in range(t))+B**t*(loss(t)+B*loss(t+1))/(1-B**2)
    print('L scaled goods',L.range())
    return L
if __name__=='__main__':
    verify()
    losses={}
    bounds={'base':('.447965','.447967'),'transfer':('.448519','.448521'),
            '1':('.446775','.446777'),'5':('.442180','.442182'),
            '10':('.436785','.436787'),'small':('.447845','.447847')}
    for case in bounds:
        a,b=losses[case]=[verify(case,i) for i in range(2)]
        gain=100*(b/a-1)
        print('B to A percent',gain.range())
        gain.check(*bounds[case])
    for i in range(2):
        gain=100*(losses['base'][i]/losses['transfer'][i]-1)
        print('policy percent',gain.range())
        gain.check(*[('.0002840','.0002852'),('-.0002673','-.0002661')][i])
    stationary=(sum(2/G**i for i in range(4))+F(4,3))/9/(1-B)
    h=power(q("1.001"),1/(alpha-1))
    for i in range(2):
        gain=100*(stationary/(h*losses['small'][i])-1)
        print('TFP +0.1% vs constant path, percent',gain.range())
        gain.check(*[('.298093','.298095'),('-.149086','-.149084')][i])
    print('PASS')
