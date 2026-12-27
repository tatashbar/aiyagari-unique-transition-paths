"""Independent corridor test for CRRA utility.
Money and stock bounds are outward integer enclosures. Probabilities use exact integers.
"""
from fractions import Fraction as Q
from functools import lru_cache
from bisect import bisect_right
from pathlib import Path
from math import isqrt
import sys

if not __debug__:
    raise SystemExit('Enable assertions')
beta=Q(24,25)
alpha=Q(9,25)
d=Q(23,25)
m=1/beta-d
B=alpha/(1-alpha)/m
N=2500*2**40
labels=(0,1)
def floor(a): return a//1
def ceil(a): return -((-a)//1)
def cap(a,b):
    assert b>0
    return (a+b-1)//b
def iroot(x,n):
    assert x>=0
    if n==2:return isqrt(x)
    if not x:return 0
    a=1<<((x.bit_length()+n-1)//n)
    while True:
        b=((n-1)*a+x//a**(n-1))//n
        if b>=a:return a
        a=b
def bracket(a,n):
    x=iroot(floor(a*N**n),n)
    assert x**n<=a*N**n<(x+1)**n
    return Q(x,N),Q(x+1,N)
@lru_cache(None)
def prices(x):
    assert type(x) in (int,Q)
    l,u=bracket(x**9,25)
    return l,u,d+m*l/x,d+m*u/x
def r(x):return prices(x)[2]
def R(x):return prices(x)[3]
def w(x):return prices(x)[0]
def W(x):return prices(x)[1]
def F(x):return d*x+m*W(x)/alpha
def cash(x,i,upper=False):
    l,u,a,b=prices(x)
    y=Q(4+2*i,5)
    if upper:return ceil(u*y*N),ceil(b*N)
    return floor(l*y*N),floor(a*N)

class ThresholdGrid:
    def __init__(self,g,step=Q('.02'),end=Q('3.4')):
        self.g=g
        self.step=floor(N*step)
        assert self.step==step*N and end%step==0
        self.grid=range(0,floor(end*N)+1,self.step)

    def make(self,law,x,upper=False):
        # Calls to iroot use the exact power of the threshold in grid units.
        inp=beta*(r(x) if upper else R(x))
        e,f=inp.numerator,inp.denominator*10
        rows=[[],[]]
        g=self.g
        for s,l,h in zip(self.grid,*law):
            L,H=l**g,h**g
            y=L*H*f
            a,b=(9*H+L)*e,(H+9*L)*e
            if upper:
                rows[0].append(s+1+iroot((y-1)//a,g))
                rows[1].append(s+1+iroot((y-1)//b,g))
            else:
                rows[0].append(s+iroot(y//a,g))
                rows[1].append(s+iroot(y//b,g))
        for t in rows:
            assert t[0]>0
            if not upper: assert all(a<b for a,b in zip(t,t[1:]))
        return rows

    def lower(self,row,amt,p):
        j=bisect_right(row,amt)
        if j==0: return amt
        if j==len(row):return row[-1]-self.grid[-1]+p*(amt-row[-1])//N
        a,b=row[j-1],row[j]
        return amt-self.grid[j-1]-cap((amt-a)*self.step,b-a)

    def prior(self,row,x,p):
        out=[]
        for i in labels:
            wage,gross=cash(x,i)
            y=[self.lower(row[i],wage+gross*a//N,p) for a in self.grid]
            out.append(y)
        return out

@lru_cache(None)
def growth(g,x):
    return bracket(beta*r(x),g)[0],bracket(beta*R(x),g)[1]

def tangent(g,lo,hi,h):
    # Factor out z-1. Bound the mean return on the segment by midpoint Jensen.
    T=lambda x:1+h*(x-1)
    assert lo==1 or hi==1
    assert growth(g,T(hi))[0]+r(T(hi))>1+h
    assert r(hi)>h
    def cell(a,b,rem):
        A,C=T(a),T(b)
        if a>=1:
            slope=r((b+C)/2)-h
            sec=(1-w(A)/A)/(A-1) if A!=1 else 1-alpha
            y=growth(g,C)[0]
            scale=sum(y**j for j in range(g))
            slack=(1-h)*slope*scale-beta*m*h*sec*(F(b)-C)
        else:
            slope=R(a)-h
            sec=(1-w(C)/C)/(C-1) if C!=1 else 1-alpha
            y=growth(g,A)[1]
            scale=sum(y**j for j in range(g))
            slack=beta*m*h*sec*(d*a+m*w(a)/alpha-A)-(1-h)*slope*scale
        if slack>0:return 1
        assert rem,(g,a,b,h,float(slack))
        z=(a+b)/2
        return cell(a,z,rem-1)+cell(z,b,rem-1)
    print('tangent',g,lo,hi,h,'cells',cell(lo,hi,20),flush=True)

def tangent_pairs(g):
    use={2:[(5000,900),(2000,913),(1400,917),(1280,920)],
         3:[(5000,921),(3000,925),(2000,930),(1600,933),(1460,935)]}
    return [(Q(z,1000),Q(h,1000)) for z,h in use[g]]

def below(g):return Q(92+g,100)
def prelim(g,start=Q('.89')):
    assert start<1 and w(start)>Q('.958')
    A=beta*(1-alpha)*m*W(start)/(g*start*start)
    assert Q('.8')*w(start)*(1-A*(1-start)/(1-below(g)))>Q('.7')
    tangent(g,start,Q(1),below(g))
    for Z,h in tangent_pairs(g):
        tangent(g,Q(1),Z,h)
    assert F(1)<5 and F(Q('4.7'))-5<Q('.8')/B and F(5)-5<1/B
    path=[Q('4.7')]
    for j in range(25):
        path.append(1+tangent_pairs(g)[0][1]*(path[-1]-1))
    L0=Q('.8')
    for x,y in reversed(list(zip(path,path[1:]))):
        L0=min(Q('.8')*w(x),L0/growth(g,y)[1])
    assert L0>1
    print('curvature',g,'first ceiling at 5',flush=True)

def pslope(g,Z):
    if r(Z)**(g-1)<=beta:return 0
    t=floor((1-bracket(beta/r(Z)**(g-1),g)[1])*N)
    assert t>=0 and (1-Q(t,N))**g*r(Z)**(g-1)>=beta
    return t

def upper_policy(g,Z,count=300,step=Q('.002'),end=Q('3.68')):
    a=ThresholdGrid(g,step,end)
    assert end<B*Q('.8')
    p=pslope(g,Z)
    resources=[]
    for i in labels:
        y,R0=cash(Z,i,True)
        resources.append([y+cap(R0*t,N) for t in a.grid])
    C=resources
    for it in range(count+1):
        upper=a.make(C,Z,True)
        nxt=[]
        for i,row in enumerate(upper):
            for j in range(1,len(row)): row[j]=max(row[j],row[j-1])
            # Store all not-yet-reached bounds as suffix minima.
            envelope=[(N-p)*mj-N*aj for aj,mj in zip(a.grid,row)]
            for j in range(len(row)-2,-1,-1):
                envelope[j]=min(envelope[j],envelope[j+1])
            q=[]
            k=0
            for m0,old in zip(resources[i],C[i]):
                while k<len(row) and row[k]<=m0:k+=1
                consumption=m0-(a.grid[k-1] if k else 0)
                if k<len(row):
                    consumption=min(consumption,cap(p*m0+envelope[k],N))
                q.append(min(old,consumption))
            assert q[0]>0 and all(x<=y for x,y in zip(q,q[1:]))
            nxt.append(q)
        if nxt==C: break
        C=nxt
    return a,upper

initial=({0:1},{0:1})
@lru_cache(None)
def old_rule(g):
    a,b= (Q('1.034'),Q('1.036')) if g==2 else (Q('1.057'),Q('1.059'))
    grid,row=upper_policy(g,b)
    result=[]
    for i in labels:
        wage,rate=cash(a,i)
        cur=[]
        for v in grid.grid:
            u=min(grid.grid[-1],100*v//86)
            j=max(0,bisect_right(row[i],wage+rate*u//N)-1)
            cur.append(j*86//100)
        result.append(cur)
    return result

def advance(policy,law,x,old):
    grid,thresholds=policy
    nxt=({}, {})
    for i in labels:
        wage,gross=cash(x,i)
        for j,n in law[i].items():
            m0=wage+gross*grid.grid[j]//N
            k=min(old[i][j],max(0,bisect_right(thresholds[i],m0)-1))
            for z in labels:
                nxt[z][k]=nxt[z].get(k,0)+n*(9 if i==z else 1)
    return nxt

def continuation(g,target,h,p,n=175):
    grid=ThresholdGrid(g,Q('.02'),Q('3.68') if target>=1 else Q('3.2'))
    z=[target]
    for _ in range(n):
        y=z[-1]
        z.append(Q(floor(N*(1+(h if y>=1 else below(g))*(y-1))),N))
    C=[[N*(8 if target>=1 else 7)//10]*len(grid.grid)]*2
    for x,t in zip(z[-2::-1],z[:0:-1]):
        C=grid.prior(grid.make(C,t),x,p)
    return grid,C

def gap(grid,row,p,law,unit,x,target):
    # Bound expected savings from above at hypothetical current stock x.
    pop=sum(law[0].values())
    assert pop>0 and pop==sum(law[1].values())
    asset=save=0
    for i in labels:
        y,r0=cash(x,i)
        Y,R0=cash(x,i,True)
        for k,q in law[i].items():
            a=k*unit
            lo=y+r0*a//N
            hi=Y+cap(R0*a,N)
            save+=q*(hi-grid.lower(row[i],lo,p))
            asset+=a*q
    diff=B*x-Q(asset,2*pop*N)
    assert diff>=0
    return B*target-Q(save,2*pop*N)-(1-Q(p,N))*R(x)*diff

def read(path):
    rows=iter(Path(path).read_text().splitlines())
    for line in rows:
        if not line.strip(): continue
        g,Z,y,h,n=map(int,line.split())
        assert g in (2,3) and n>0
        tests=[]
        for _ in range(n):
            m,*z=map(int,next(rows).split())
            assert len(z)==m>0
            tests.append([Q(a,10**9) for a in z])
        yield g,Q(Z,10**9),Q(y,10**9),Q(h,1000),tests

def level(g,Z,y,h,rows,start):
    assert Z>y>start
    assert any(H==h and Z<=z for z,H in tangent_pairs(g))
    assert rows[-1][-1]==Z
    n=max(map(len,rows))
    assert min(rows[-1])>=start
    assert all(1<=u<=Z for row in rows for u in row)
    p=pslope(g,Z)
    grid,C0=continuation(g,y,h,p)
    bounds=[None]*(n+1)
    policy=None
    ngap=1
    tested=0
    for trial in rows:
        laws=[initial]*(n+1)
        for j in range(n,1,-1):
            if bounds[j] is not None:
                if policy is None: policy=upper_policy(g,Z)
                laws[j-1]=advance(policy,laws[j],bounds[j],old_rule(g))
        C=C0
        cur=y
        for lag,v in enumerate(trial,1):
            if bounds[lag] is None or bounds[lag]<v:
                q=grid.make(C,cur)
                delta=gap(grid,q,p,laws[lag],N//500,v,cur)
                assert delta>0,(g,Z,y,h,lag,v,float(delta))
                ngap=min(ngap,delta)
                bounds[lag]=v
                tested+=1
            else:
                q=grid.make(C,cur)
            cur=bounds[lag]
            C=grid.prior(q,cur,p)
    print('level',g,Z,y,'tests',tested,'minimum margin in 1e-14 units',floor(ngap*10**14),flush=True)

def start_bounds(g):
    rlo,rhi={2:(103900,103902),3:(103733,103736)}[g]
    z1=m/(Q(rhi,100000)-d)
    z2=m/(Q(rlo,100000)-d)
    assert (z1/Q('1.10'))**25>Q('.89')**16
    assert (z2/Q('.90'))**25<Q('1.25')**16
    return Q('1.25')

def geometry(g):
    rlo,rhi={2:(103900,103902),3:(103733,103736)}[g]
    a,b= (Q('1.034'),Q('1.036')) if g==2 else (Q('1.057'),Q('1.059'))
    assert a**16<(m/(Q(rhi,100000)-d))**25
    assert b**16>(m/(Q(rlo,100000)-d))**25
    assert Q('.861')**16*Q('1.10')**25<1<Q('1.18')**16*Q('.90')**25
    assert a*Q('.861')>Q('.89') and b*Q('1.18')<Q('1.25')
    A=Q('3.68')
    assert A<B*Q('.8')
    assert A*R(Q('.89'))+Q('.8')*W(Q('.89'))<A*r(Q('1.27'))+Q('.8')*w(Q('1.27'))

def run(g,path):
    geometry(g)
    prelim(g)
    z=Q(5)
    for i,Z,y,h,rows in read(path):
        if i!=g: continue
        assert Z==z
        level(g,Z,y,h,rows,start_bounds(g))
        z=y
    assert z==Q('1.27' if g==2 else '1.42')
    print('verified final ceiling',g,z,flush=True)

if __name__=='__main__':
    for g in map(int,sys.argv[1:] or ('2','3')):
        run(g,Path(__file__).with_name('corridor.witness'))
