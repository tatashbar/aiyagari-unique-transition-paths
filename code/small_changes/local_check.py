"""Stationary tables -> independent local quadratic test and area.
Inputs are Version 1.2 endpoint policy and tail witnesses only.
All arithmetic in tests is integer or rational."""
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
if not __debug__: raise SystemExit('Enable assertions')
folder=Path(__file__).resolve().parents[1]/'paper2_inputs/benchmark'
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
def root(a,n):
    def endpoint(x):
        assert x>0
        w=x*D**(n-1)
        l,h=0,2*D
        while h**n<w: h*=2
        while h-l>1:
            c=(h+l)//2
            if c**n>w: h=c
            else: l=c
        assert l**n<=w<=h**n
        return l,h
    return lattice(endpoint(a.lo)[0],endpoint(a.hi)[1])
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
    def cost(i,b):
        c,delta=state(i,b)
        H=(1+m*b)**n
        U=(1+m*delta/(1+m*b))**n
        M=lattice((4+2*i)*D//5)*Q('.36')-e*b
        p=lattice((9-8*i)*D//10)
        t=theta if i else Box(1)
        tilt=h*e*c*(1-tau*c**g/H)/g
        if g>2 and not i and b.hi<=D//100:
            a,z=[state(j,Box(0))[0] for j in (0,1)]
            assert Q('.96')*R*c**g*(p/a**g+(1-p)/z**g)<1
            C=h*R*(R-k*G*t)
            E=h*R*M+tilt
            F=Box(0)
        else:
            if g==2: P=Box(1)
            else:
                s=lattice(max(0,b.lo+delta.lo),min(top,b.hi+delta.hi))
                ratio=state(1,s)[0]/state(0,s)[0]
                f=lattice(min(ratio.hi,max(ratio.lo,theta.lo)))
                w=1-p+p*f**g
                P=lattice(((p*f**(g+1)+(1-p)*theta)/(w*root(w,g))).lo)
            J=1+k*P
            C=h*k*R*(P*R/J-G*t)-R**2*(h-U)**2/(4*U*J)
            E=tilt+R*M*(h*(2*J-1)-U)/(2*J)
            F=-U*M**2/(4*J)
        assert C.lo>0,(g,i,b.lo,C.lo)
        # e*S = alpha, exactly
        value=H*g*(E**2/(4*C)-F)/(c**(g+1)*h*tau*Q('.36'))
        return max(0,value.hi)
    grid=list(range(0,30*D,D//100))+list(range(30*D,top,D//25))+[top]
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
    assert 1000*upper < (346,293,500,801)[g-2]*D*mass
run(2,103900,103902,2,4100,700,100000,96000,100000)
run(3,103733,103736,4,3404,1641,99266,104200,103630)
run(4,103552,103555,7,2028,1525,98885,94310,98280)
run(5,103360,103364,10,1418,1435,98660,83590,94830)
