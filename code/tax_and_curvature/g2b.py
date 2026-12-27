"""Second check of the moving gamma-two path comparison.
Exact integer endpoint interpolation, direct augmented principal minors and signed jumps.
Depends on the annual benchmark endpoint enclosures in Paper 2.
"""
from math import isqrt
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
if not __debug__: raise SystemExit('Enable assertions')
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'paper2_inputs'/'benchmark'
D=10**14
class Box:
    def __init__(self,l,h=None,scaled=False):
        if h is None: h=l
        if scaled: self.lo,self.hi=l,h
        else: self.lo,self.hi=l*D//1,-(-h*D//1)
        assert self.lo<=self.hi
    def __neg__(a): return Box(-a.hi,-a.lo,True)
    def __add__(a,b):
        b=box(b)
        return Box(a.lo+b.lo,a.hi+b.hi,True)
    __radd__=__add__
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return -a+b
    def __mul__(a,b):
        b=box(b)
        v=[x*y for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return Box(min(v)//D,-(-max(v)//D),True)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=box(b)
        assert b.lo>0
        v=[(x*D,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return Box(min(x//y for x,y in v),max(-(-x//y) for x,y in v),True)
    def __rtruediv__(a,b): return box(b)/a
    def __pow__(a,n):
        if n<0: return 1/(a**-n)
        if n==0: return Box(1)
        if n==1: return a
        b=a**(n//2)
        return b*b*a if n%2 else b*b
    def __lt__(a,b): return a.hi<box(b).lo
    def __gt__(a,b): return a.lo>box(b).hi

def box(x): return x if isinstance(x,Box) else Box(x)
def lattice(lo,hi=None):
    return Box(lo,hi,True)

def sqrt(a):
    assert a.lo>0
    return lattice(isqrt(a.lo*D),isqrt(a.hi*D)+1)
def sq(a):
    x=a*a
    return lattice(max(0,x.lo),x.hi)
def root(a,n):
    assert n==2
    return sqrt(a)
def rows(name):
    return [tuple(map(int,l.split())) for l in (folder/name).read_text().splitlines()]
mass=10**22

def run(g,lo,hi,n,m,k,h,tau,theta):
    m,k,h,tau,theta=[lattice(v*D//100000) for v in (m,k,h,tau,theta)]
    R=lattice(lo*D//100000,hi*D//100000)
    e=Q('.64')*(R-Q('.92'))
    G=root(Q('.96')*R,g)
    rhos=100000+(3*(hi-lo) if g>2 else 0)
    tables=[rows(f'R{g}_{r}.txt') for r in (lo,hi)]
    top=tables[0][-1][0]
    assert top==tables[1][-1][0]
    def saving(j,i,x):
        T=tables[j]
        a=bisect_right(T,(x+1,))-1
        a=min(a,len(T)-2)
        u,v=T[a:a+2]
        assert u[0]<=x<=v[0]
        l=3+i-2*j
        y=(x-u[0])*v[l]+(v[0]-x)*u[l]
        d=v[0]-u[0]
        rate=(hi if j else lo)
        num=rate*x*d+((4+2*i)*D//5*d-y)*100000
        d*=100000
        return (num+(d-1)*j)//d
    @lru_cache(None)
    def move(i,x):
        # s(a)-a decreases. Use unscaled maps at curvature two.
        a=min(top,(x*rhos+99999)//100000)
        b=x*100000//rhos
        l=saving(0,i,a)-a
        u=saving(1,i,b)-b
        return lattice(min(l,l*100000//rhos),max(u,-(-u*rhos//100000)))
    def state(i,b):
        left,right=move(i,b.lo),move(i,b.hi)
        y=lattice((4+2*i)*D//5)
        c=lattice(((R-1)*lattice(b.lo)+y-left).lo,
                  ((R-1)*lattice(b.hi)+y-right).hi)
        return c,lattice(right.lo,left.hi)
    # Enclose r(y) and secants from y to one. Replacing the other
    # endpoint by x within 10^-6 of one perturbs each slope by at most 10^-6.
    eta=D//10**6
    eps=lattice(-eta,eta)
    pR=R+eps
    depreciation=Box(Q('.92'))
    beta=Box(Q('.96'))
    stableQ=sqrt(beta*pR)
    statS=Q('.5625')/(R-depreciation)
    assert 49*(1+Q('1.5')/(Q('1.4')*Q('.97')))<110
    assert Q('.96')>Q('.97')**2 and Q('.007')*110<1
    @lru_cache(None)
    def endpoint(z):
        v=Q(z,D)
        # Binomial f(1+v,1) enclosure by absolute coefficient tail bound.
        assert abs(v)<=Q('.24')
        f=term=Q('.36')
        for a in range(2,28):
            term*=v*(Q('.36')+1-a)/a
            f+=term
        err=abs(v)**27/(1-abs(v))
        slope=Box(f-err,f+err)
        factor=(1+v*slope)/Box(1+v)
        sec=(R-depreciation)*(1-slope)/Box(1+v)
        return slope,sec,depreciation+(R-depreciation)*factor
    def prices(l,u):
        f0,e0,r0=endpoint(u)
        f1,e1,r1=endpoint(l)
        f=lattice(f0.lo-eta,f1.hi+eta)
        e=lattice(e0.lo-eta,e1.hi+eta)
        r=lattice(r0.lo,r1.hi)
        v=lattice(l-eta,u+eta)
        return f,e,r,v,r*stableQ,stableQ*sqrt(pR*r)
    print("grid",*range(-35,241,5))
    pricesets=[prices(l,l+D//200) for l in range(-7*D//200,48*D//200,D//200)]
    def cost(i,b0):
        c0,mov=state(i,b0)
        delta=D//10000
        grow=lattice(-delta,delta)
        b=lattice(max(0,b0.lo-delta),b0.hi+delta)
        c=c0+grow
        sm=lattice(max(0,b0.lo+move(i,b0.lo).lo),min(top,b0.hi+move(i,b0.hi).hi))
        cl=state(0,sm)[0]+grow
        ch=state(1,sm)[0]+grow
        f=ch/cl
        p=Box(Q(9-8*i,10))
        l0=lattice(min(f.hi,3*D//2))
        l1=lattice(max(D,f.lo))
        assert l0.hi>=l1.lo
        p0=(1-p+p*l0)/sqrt(1-p+p*l0**2)
        p1=(1-p+Q('1.5')*p*l1**2)/((1-p+p*l1**2)*sqrt(1+Q('1.25')*p))
        H=(1+m*b)**2
        t=m*(mov+2*grow)/(1+m*b)
        U=1+t*(2+t)
        V=1-tau*sq(c)/H
        value=0
        for j,ps in enumerate((p0,p1)):
            P=lattice(min(D,ps.lo))
            L=k*U*P
            A=U+L
            for f,e,r,v,t0,t1 in pricesets:
                M=f*Q(4+2*i,5)-e*b
                T=t1 if j else t0
                B=-r*(U-1+2*L)+e*V*v*Q(j+1,2)
                C=L*sq(r)-k*T
                DD=-(U+2*L)*M
                E=2*L*r*M+e*c*V/2
                F=L*sq(M)
                J=4*A*C-sq(B)
                assert J.lo>0 and C.lo>0,(i,j,b0.lo,v.lo,C.lo,J.lo)
                if v.lo>0:
                    q=E-(B*DD+J*b/v)/(2*A)
                    adjust=lattice(max(0,q.lo))
                    E=E-adjust
                    F=F-adjust*b/v
                # After cancellation of 4 C, the negative discriminant of the
                # charged polynomial is (4J-2D' sigma)t - sigma² t² - d.
                D1=4*C*DD-2*B*E
                F1=4*C*F-sq(E)
                sigma=3*v/(2*c)
                a=4*J-2*D1*sigma
                disc=sq(D1)-4*J*F1
                if disc.hi<=0:continue
                rad=sq(a)-4*sq(sigma)*disc
                assert a.lo>0 and rad.lo>0,(i,j,b0.lo,v.lo,a.lo,rad.lo)
                t=2*disc/(a+sqrt(rad))
                charge=2*H*t/(4*C*c**3*e*tau*statS)
                value=max(value,charge.hi)
        return value
    grid=list(range(0,30*D,D//20))+list(range(30*D,top,D//5))+[top]
    costs=[[cost(i,lattice(a,b)) for a,b in zip(grid,grid[1:])] for i in (0,1)]
    print('pivots positive',g,flush=True)
    def tails(j):
        if g==2:
            a=[((4-t)*u[0]+t*v[0])//4 for u,v in zip(tables[j],tables[j][1:]) for t in range(4)]+[top]
            data=rows('tails2_114.txt' if j else 'tails2_004.txt')
        else:
            a=[x for l,r,q in ((0,15,4000),(15,25,2000),(25,40,1000),(40,55,100),(55,top//D,20)) for x in range(l*D,r*D,D//q)]+[top]
            data=rows(f'q{g}_{j}.txt')
        assert len(a)==len(data)+1
        data+=[(0,0),(mass//2,mass//2)]
        policy=[[saving(j,i,x) for x in a] for i in (0,1)]
        for f in policy: assert f==sorted(f) and 0<=f[0]<=f[-1]<=top
        for ix,x in enumerate(a[:-1]):
            u,v=[bisect_right(f,x) for f in policy]
            aa=data[min(u-j,len(a)-1) if u else -1][0]
            bb=data[min(v-j,len(a)-1) if v else -1][1]
            sign=1 if j else -1
            assert sign*(10*data[ix][0]-9*aa-bb)>0,(g,j,ix)
            assert sign*(10*data[ix][1]-aa-9*bb)>0,(g,j,ix)
        # Strict tails above grid points bracket the weak tails at cost jumps.
        from bisect import bisect_left
        result=[]
        for x in grid[1:-1]:
            if j: pos=bisect_left(a,-(-x*100000//rhos))-1
            else: pos=min(len(a)-1,bisect_left(a,-(-x*rhos//100000)))
            result.append(data[pos])
        return result
    L,U=tails(0),tails(1)
    upper=0
    for i,row in enumerate(costs):
        upper+=row[0]*mass//2
        for old,new,l,u in zip(row,row[1:],L,U):
            assert l[i]<=u[i]
            upper+=(new-old)*(u[i] if new>old else l[i])
    print('curvature',g,'cost numerator',upper,'denominator',D*mass,flush=True)
    assert upper*10<9*D*mass
run(2,103900,103902,2,4100,700,100000,96000,100000)
