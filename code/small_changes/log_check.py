"""Independent log benchmark replay. Exact integer tests.
Version 1.2 household files and multipliers are candidate data, not outcomes.
"""
from pathlib import Path
from bisect import bisect_right, bisect_left
from fractions import Fraction as Q
from functools import lru_cache
import sys
if not __debug__: raise SystemExit('Enable assertions')
folder=Path(__file__).resolve().parents[1]/'paper2_inputs/annual'
N=10**14
RATES=(104044,104049)
def parse(x):
    u,v=x.split('.')
    assert len(v)==14 and u.isdigit() and v.isdigit()
    return int(u+v)
def candidate(r):
    rows=[tuple(map(parse,line.split())) for line in (folder/f'R{r}.txt').read_text().splitlines()]
    assert all(len(row)==5 for row in rows)
    return list(zip(*rows))
def savings(table,r,i,col):
    return [x*r//100000+(4+2*i)*N//5-c for x,c in zip(table[0],table[col+i])]
def interpolate(y,z,left,right,x):
    return (right-x)*y+(x-left)*z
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
def quadratic(tables,multiplier):
    k=[tuple(map(int,line.split())) for line in Path(multiplier).read_text().splitlines()]
    assert len(k)==14000 and all(len(t)==2 and min(t)>0 for t in k)
    paths=[]
    for j,t in enumerate(tables):
        paths.append((t[0],*(savings(t,RATES[j],i,3-2*j) for i in (0,1))))
    @lru_cache(None)
    def save(i,x):
        out=[]
        for j,path in enumerate(paths):
            a,b=path[0],path[1+i]
            t=bisect_right(a,x)-1
            z=interpolate(b[t],b[t+1],a[t],a[t+1],x)
            d=a[t+1]-a[t]
            out.append((z+j*(d-1))//d)
        return lattice(*out)
    def con(i,x):
        return R*lattice(x)+ell[i]-save(i,x)
    ell=[Q('.8'),Q('1.2')]
    R=lattice(104044*10**9,104049*10**9)
    h=Box(Q('.96'))
    e=Q('.64')*(R-Q('.92'))
    tau=Q('.95')
    step=10**12
    for i in (0,1):
        p=Box(Q(9-8*i,10))
        worst=100*D
        gap=10**30
        for t in range(14000):
            a,b=t*step,(t+1)*step
            x=lattice(a,b)
            c=lattice(con(i,a).lo,con(i,b).hi)
            s0,s1=save(i,a),save(i,b)
            change=lattice(s1.lo-b,s0.hi-a)
            H=1+Q('.042')*x
            U=1+Q('.042')*change/H
            M=Q('.36')*ell[i]-e*x
            ki=lattice(k[t][i]*100)
            tilt=h*e*c*(1-tau*c/H)
            cap=Q('.180')+Q(t,4000)+10000*(t>=3980)
            V=cap*c**2/H
            if i==0 and t==0:
                assert h*R*c*(p/con(0,0)+(1-p)/con(1,0))<1
                C=R**2*(h-ki)
                E=tilt+h*R*M
                A,B,L=Box(1),Box(0),Box(0)
            else:
                lo,hi=s0.lo,s1.hi
                assert 0<=lo<=hi<=140*D
                pool=k[min(13999,lo//step):hi//step+1]
                u,v=[lattice(min(column)*100) for column in zip(*pool)]
                f,g=[lattice(con(j,lo).lo,con(j,hi).hi) for j in range(2)]
                L=g/f
                target=v/u
                l=lattice(min(L.hi,max(L.lo,target.lo)),min(L.hi,max(L.lo,target.hi)))
                P=(p*l*l*u+(1-p)*v)/(h*(1+p*(l-1)))**2
                P=lattice(P.lo)
                # Shift the outgoing asset coordinate by a fixed multiple
                # of X to obtain small off-diagonal entries. Keep the raw
                # three-variable form, including the cost allowance V.
                A=U*(1+P)
                near=(h+U)/(2*A)
                d=lattice((near.lo+near.hi)//2)
                C=R**2*(h*(1-d)+U*d*((1+P)*d-1)-ki)
                B=R*(U*(2*d*(1+P)-1)-h)
                L=-U*M
                E=tilt+R*(h-U*d)*M
            # A z^2+C X^2+V v^2+B z X+L z v+E X v.
            minor=4*A*C-B**2
            det=minor*V-C*L**2-A*E**2+B*L*E
            assert A.lo>0 and minor.lo>0 and det.lo>0,(i,t,minor.lo,det.lo)
            worst=min(worst,minor.lo)
            gap=min(gap,det.lo)
        print('state',i,'minimum 4x minor and 4x determinant in 1e-14 units',worst,gap,flush=True)

def residual(r,i,upper,triple):
    c,l,h=triple
    return (1 if upper else -1)*(24*r*c*((9-8*i)*h+(1+8*i)*l)-25000000*l*h)

def household(table,r):
    x=table[0]
    assert x[0]==0 and x[-1]==400*N and all(a%100000==0 for a in x)
    assert all(a<b for a,b in zip(x,x[1:]))
    end=x.index(140*N)
    count=0
    for i in range(2):
        assert all(0<l<=h<=l+N//100000 for l,h in zip(table[1+i],table[3+i]))
        for upper in (False,True):
            k=3 if upper else 1
            f=table[k+i]
            s=savings(table,r,i,k)
            assert s[0]>=0 and s[-1]<=400*N and s[end]<=x[end]
            for j,(a,b) in enumerate(zip(s,s[1:])):
                assert 0<=1000*(b-a)<=999*(x[j+1]-x[j])
                if upper and b==0: continue
                # Express current and successor consumption over successive
                # intervals of saving. Test endpoints and interior vertex.
                left=bisect_right(x,a)-1
                right=bisect_left(x,b)
                for m in range(left,max(left+1,right)):
                    u,v=x[m:m+2]
                    assert u<=v and max(a,u)<=min(b,v)
                    def endpoints(t,side):
                        den=(b-a) or 1
                        c=interpolate(f[j],f[j+1],a,b,t) if b>a else f[j+side]
                        return (c*(v-u),*(den*interpolate(y[m],y[m+1],u,v,t)
                                          for y in (table[k],table[k+1])))
                    z=endpoints(max(a,u),0)
                    w=endpoints(min(b,v),1)
                    d=tuple(q-p for p,q in zip(z,w))
                    # F(t)=A*t^2+B*t+C.
                    C=residual(r,i,upper,z)
                    A=residual(r,i,upper,d)
                    F=residual(r,i,upper,w)
                    B=F-A-C
                    assert C>=0 and F>=0
                    if -2*A<B<0: assert 4*A*C>=B*B
                    count+=1
    print('endpoint',r,'policy segments',count,flush=True)

def witness(name):
    w=[tuple(map(int,s.split())) for s in (folder/name).read_text().splitlines()]
    assert all(len(x)==2 for x in w)
    return w

def mean(table,r,j):
    x=table[0]
    n=x.index(140*N)+1
    w=witness(f'witness{j}{1-j}.txt')
    assert len(w)==n
    cap=(4579,-4750)[j]*N//1000
    sign=1-2*j
    demand=Q(9,16)/(Q(r,100000)-Q('.92'))
    assert sign*demand>Q(cap,N)
    for i in range(2):
        y=savings(table,r,i,1+2*j)[:n]
        v=[a[i]*10000 for a in w]
        future=[9*v[l]+a[1-i]*10000 for l,a in enumerate(w)]
        current=[10*(cap+v[l]-sign*x[l]) for l in range(n)]
        # Both sides affine between a knot and any next-knot preimage.
        for t,s in enumerate(y):
            l=min(n-2,bisect_right(x,s)-1)
            assert x[l]<=s<=x[l+1]
            lhs=interpolate(future[l],future[l+1],x[l],x[l+1],s)
            assert lhs<current[t]*(x[l+1]-x[l])
        for m,u in enumerate(x[:n]):
            if y[0]<u<y[-1]:
                l=bisect_right(y,u)-1
                rhs=interpolate(current[l],current[l+1],y[l],y[l+1],u)
                assert future[m]*(y[l+1]-y[l])<rhs
    print('endpoint',r,'mean clearing sign passed',flush=True)

def tail(table):
    w=witness('tail.txt')
    n=table[0].index(140*N)+1
    def grid(y):
        values=[4*y[0]]
        for j in range(1,n):
            step=1 if table[0][j]>5*N else 4
            for h in range(step,5,step):
                values.append(h*y[j]+(4-h)*y[j-1])
        return values
    x=grid(table[0])
    assert len(w)==len(x)
    for i in range(2):
        s=grid(savings(table,RATES[1],i,1))
        for j,t in enumerate(s):
            a=bisect_left(x,t)
            assert x[a]>=t and (a==0 or x[a-1]<t)
            lhs=9*w[a][i]+w[a][1-i]-10*w[j][i]
            if 5*x[j]>=199*4*N: lhs+=10**13
            assert lhs<105*10**4
    print('stationary probability at or above 39.8 below 105e-9',flush=True)

def run():
    tables=[candidate(r) for r in RATES]
    for j,table in enumerate(tables):
        household(table,RATES[j])
        mean(table,RATES[j],j)
    tail(tables[1])
    assert Q('.4')+400*Q('.96')*Q('1.04049')<400
    quadratic(tables,Path(__file__).with_name('onek.txt'))
    S=Q('.5625')/(Q('1.04044')-Q('.92'))
    cost=Q('.18')+Q('.025')*S+10000*Q('0.000000105')
    assert cost<Q('.298')<Q('.96')*Q('.95')*Q('.36')
    print('expected cost < .298 < .32832')
if __name__=='__main__': run()
