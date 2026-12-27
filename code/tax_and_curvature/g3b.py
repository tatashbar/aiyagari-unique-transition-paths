"""Independent inputs, stationary-tail checks and signed-jump integration for g3b.cpp.

Only the four integer endpoint and tail witness files are read from the
benchmark directory. All enclosures sent to the binary are on the 10^-14 grid.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit('Enable assertions')
folder = Path(__file__).resolve().parents[1]/'paper2_inputs'/'benchmark'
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

def stationary():
    """Enclose consumption, net saving and successor wealth using scaled assets."""
    lo,hi=103733,103736
    g=3
    R=lattice(lo*D//100000,hi*D//100000)
    rhos=100000+3*(hi-lo)
    tables=[rows(f'R{g}_{r}.txt') for r in (lo,hi)]
    top=100*D
    for table in tables:
        assert table[0][0]==0 and table[-1][0]==top
        assert all(u[0]<v[0] for u,v in zip(table,table[1:]))
        assert all(len(t)==5 and 0<t[1]<=t[3] and 0<t[2]<=t[4] for t in table)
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
        # Net saving decreases in scaled assets. The scaled support ends at top.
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

    def tails(j,grid):
        a=[x for l,r,q in ((0,15,4000),(15,25,2000),(25,40,1000),(40,55,100),(55,100,20))
           for x in range(l*D,r*D,D//q)]+[top]
        data=rows(f'q3_{j}.txt')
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
        result=[]
        for x in grid[1:-1]:
            if j: pos=bisect_left(a,-(-x*100000//rhos))-1
            else: pos=min(len(a)-1,bisect_left(a,-(-x*rhos//100000)))
            result.append(data[pos])
        return result
    def bounds(i,b):
        c,change=state(i,b)
        # Increasing saving, bounded by the stationary support.
        s=lattice(max(0,b.lo+move(i,b.lo).lo),min(top,b.hi+move(i,b.hi).hi))
        return c,change,s
    return top,R,bounds,tails

def expand(x,eps=D//10000):
    return lattice(x.lo-eps,x.hi+eps)

@lru_cache(None)
def price(v):
    # Binomial secant of (1+v)^(9/25), powers 0..39. The absolute values
    # of the omitted coefficients are below one, so a geometric tail works.
    assert abs(v)<1
    term=f=Q(9,25)
    for a in range(2,41):
        term*=v*(Q(9,25)+1-a)/a
        f+=term
    err=abs(v)**40/(1-abs(v))
    slope=Box(f-err,f+err)
    return slope,(1-slope)/Box(1+v),(1+v*slope)/Box(1+v)

def line(out,*a):
    print(*(v for x in a for v in (x.lo,x.hi)),file=out)

def prep(path,db,dv):
    assert db>0 and dv>0
    B,R,state,tails=stationary()
    num=lambda a: Box(Q(a,1000))
    one=Box(1)
    S=Box(Q(9,16))/(R-num(920))
    R=expand(R,D//1000000)
    G=root(num(960)*R,3)
    grid=list(range(0,15*D,db*D//1000))+list(range(15*D,30*D,db*D//500))+list(range(30*D,B,db*D//200))+[B]
    vgrid=sorted(set(list(range(-56,0,dv))+list(range(0,343,dv))+[343]))
    with open(path,'w') as out:
        print(len(grid)-1,len(vgrid)-1,file=out)
        for a,l in zip(vgrid,vgrid[1:]):
            v=Box(Q(a,1000),Q(l,1000))
            # Both secants decrease in v, as does the marginal product.
            f,e,z=[lattice(x.lo,y.hi) for x,y in zip(price(Q(l,1000)),price(Q(a,1000)))]
            r=expand(num(920)+(R-num(920))*z,D//1000000)
            e=expand(e*(R-num(920)),D//1000000)
            f=expand(f,D//1000000)
            line(out,v,f,e,r,e*S,r*G,root(R*r**2,3)*G,root(R**2*r,3)*G)
        for i in (0,1):
            p=num(900-800*i)
            for x,y in zip(grid,grid[1:]):
                c,ds,s=state(i,lattice(x,y))
                b=lattice(max(0,x-D//10000),y+D//10000)
                c,ds=expand(c),expand(ds,D//5000)
                L=expand(state(1,s)[0])/expand(state(0,s)[0])
                H=(one+num(37)*b)**3
                U=(one+num(37)*ds/(one+num(37)*b))**3
                V=one-num(843)*c**3/H
                coeff=[]
                for J in (one,num(1380)):
                    for j in (1,2,3):
                        def calc(t):
                            l=lattice(t)
                            return (one-p+p*l**j*J**(4-j))/(root(one-p+p*l**3,3)**j*root(one-p+p*J**3,3)**(4-j))
                        coeff.append(lattice(min(calc(L.lo).lo,calc(L.hi).lo)))
                line(out,b,c,H,U,V,*coeff)
    return grid,vgrid,tails

def integrated(cost,lower,upper):
    # Signed jumps in cost applied to joint tails. The initial mass in
    # each state is half, and the last bin covers the top endpoint.
    n=len(lower)+1
    assert len(upper)==n-1 and len(cost)==2*n and min(cost)>=0
    weighted=0
    for i in (0,1):
        c=cost[n*i:n*(i+1)]
        weighted+=c[0]*(mass//2)
        for k,(a,b) in enumerate(zip(c,c[1:])):
            weighted+=(b-a)*(upper[k][i] if b>a else lower[k][i])
    return Q(weighted,10**7*mass)

if __name__=='__main__':
    db,dv,dd=map(int,sys.argv[1:] or (40,8,60))
    with tempfile.TemporaryDirectory() as d:
        src=Path(__file__).with_name('g3b.cpp')
        exe=d+'/run'
        subprocess.run(['g++','-static','-std=c++17','-O3','-ffp-contract=off',str(src),'-o',exe],check=True)
        grid,vg,tails=prep(d+'/in',db,dv)
        print('grid',*vg,flush=True)
        lo=tails(0,grid)
        hi=tails(1,grid)
        with open(d+'/in') as f,open(d+'/out','w') as out:
            subprocess.run([exe,str(dd)],stdin=f,stdout=out,check=True)
        lines=Path(d+'/out').read_text().splitlines()
        assert len(lines)==len(vg)-1
        mx=0
        for j,row in enumerate(lines):
            cost=list(map(int,row.split()))
            val=integrated(cost,lo,hi)
            print(vg[j],float(val),max(cost)/1e7,flush=True)
            mx=max(mx,val)
        print('MAX',mx,float(mx))
        assert mx*1000<990
