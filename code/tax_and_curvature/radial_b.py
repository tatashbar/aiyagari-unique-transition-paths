"""Stationary tables -> independent local quadratic test and area.
Inputs are the endpoint policy and tail witnesses of Paper 2 only.
All arithmetic in tests is integer or rational."""
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
if not __debug__: raise SystemExit('Enable assertions')
import sys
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

def run(g,name,m,tau,base,linear,quad,threshold,den=10**12):
    lo,hi={2:(103900,103902),3:(103733,103736),4:(103552,103555),5:(103360,103364)}[g]
    h=Box(Q(".96"))
    m,tau,base,linear,quad,threshold=map(Q,(m,tau,base,linear,quad,threshold))
    k=[tuple(map(int,t.split())) for t in Path(__file__).with_name(name).read_text().splitlines()]
    assert len(k)=={2:11000,3:10000,4:9500,5:9000}[g]
    assert all(len(a)==2 and max(a)<=den//4 and min(a)>0 for a in k)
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
    # R^2/(beta R)^(1+1/g) increases with R.
    factor=lattice(R.lo)/(h*root(h*lattice(R.lo),g))
    step=D//100
    grid=list(range(0,top+1,step))
    assert grid[-1]==top and len(grid)==len(k)+1
    assert quad>=0 and threshold>=0
    weights=[i*D//den for t in k for i in t]
    assert D%den==0
    err=D//(10**7)
    eps=1000 if g==2 else 500
    Eps=lattice(-err,err)
    r=R*(1+Eps)
    def cost(i,t,mul):
        a,b=grid[t:t+2]
        x=lattice(a,b)
        p=lattice((9-8*i)*D//10)
        c,change=state(i,x)
        H=(1+m*x)**g
        U=(1+m*change/(1+m*x))**g
        M=(Q('.36')+Eps)*Q(4+2*i,5)-(e+Eps)*x
        ki=lattice(weights[2*t+i])
        assert 79*D//100<c.lo<=c.hi<6*D
        tilt=h*c*(e*(1-tau*c**g/H)+Eps)/g
        cap=base+linear*Q(a if linear>=0 else b,D)+quad*max(0,Q(a,D)-threshold)**2
        if g==3 and i==0 and t==0: cap+=Q(".03")
        V=cap*c**(g+1)/(g*H)
        if i==0 and t==0:
            low,high=[state(j,Box(0))[0] for j in (0,1)]
            assert h*R*c**g*(p/low**g+(1-p)/high**g)<Q('.998')
            C=R**2*(mul*h-ki)+(2+Eps)*Eps*R**2*mul*h
            E=tilt+mul*h*r*M
            A,B,L=Box(1),Box(0),Box(0)
        else:
            a0=max(0,a+move(i,a).lo)
            b0=min(top,b+move(i,b).hi)
            first=min(len(k)-1,a0//step)
            end=b0//step+1
            u,v=[lattice(min(weights[2*first+j:2*end:2])) for j in (0,1)]
            f,z=[state(j,lattice(a0,b0))[0] for j in range(2)]
            ratio=z/f
            target=v/u
            ell=lattice(min(ratio.hi,max(ratio.lo,target.lo)),min(ratio.hi,max(ratio.lo,target.hi)))
            w=1-p+p*ell**g
            P=lattice((factor*(p*ell**(g+1)*u+(1-p)*v)/(w*root(w,g))).lo)
            # Shift the outgoing asset coordinate by a fixed multiple
            # of X to obtain small off-diagonal entries. Keep the raw
            # three-variable form, including the cost allowance V.
            A=U*(mul+P)
            near=mul*(h+U)/(2*A)
            d=lattice((near.lo+near.hi)//2)
            Y=mul*h*(1-d)+U*d*((mul+P)*d-mul)
            C=R**2*(Y-ki)+(2+Eps)*Eps*R**2*Y
            B=r*(U*(2*d*(mul+P)-mul)-mul*h)
            L=-mul*U*M
            E=tilt+mul*r*(h-U*d)*M
        # A z^2+C X^2+V v^2+B z X+L z v+E X v.
        minor=4*A*C-B**2
        det=minor*V-C*L**2-A*E**2+B*L*E
        assert A.lo>0 and minor.lo>0 and det.lo>0,(i,t,minor.lo,det.lo)
        req=(C*L**2+A*E**2-B*L*E)/minor
        fee=req*g*H/c**(g+1)
        shock=Q(".92")*x+(Q(".36")+Eps)*((R-Q(".92"))*x+Q(4+2*i,5))
        initial=U*H*g*Q("1.001")*shock**2/(4*c**(g+1))
        return minor.lo,det.lo,fee.hi,initial.hi
    fees=[];starts=[]
    for i in (0,1):
        margins=[cost(i,t,Box(Q(j,10**6))) for t in range(len(k)) for j in (10**6-eps,10**6+eps)]
        print('gamma',g,'state',i,'minimum 4x minor and 4x determinant in 1e-14 units',
              *list(map(min,zip(*margins)))[:2],flush=True)
        fees.append([max(a[2],b[2]) for a,b in zip(margins[::2],margins[1::2])])
        starts.append([max(a[3],b[3]) for a,b in zip(margins[::2],margins[1::2])])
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

    upper=tails(1)
    lower=tails(0)
    def bound(cost):
        num=0
        for i,v in enumerate(cost):
            num+=mass//2*v[0]
            for x,y,l,r in zip(v,v[1:],lower,upper):
                assert l[i]<=r[i]
                num+=(y-x)*(r[i] if y>x else l[i])
        return Q(num,D*mass)
    assert bound(fees) <= Q(".24688180" if g==2 else ".30142839")
    assert bound(starts) <= Q("13.88148673" if g==2 else "20.34032090")
    print('cost and initial cost ceilings in 1e-8 units',*[-(-bound(t)*10**8//1) for t in (fees,starts)],flush=True)
run(2,"g2k.txt",".042","1",".18",".027",".1","16")
run(3,"g3k.txt",".04","1",".19",".029",".05","16")
