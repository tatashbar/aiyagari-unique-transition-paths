"""Scaled-start bounds. Python 3.10+, integer and rational arithmetic only.
Implements the method of Section 14.1–2 with a two-sided tangent,
coarser endogenous grids and a modified one-step test.
"""
from itertools import accumulate
from fractions import Fraction as Q
from functools import lru_cache
from bisect import bisect_left
from math import floor
if not __debug__: raise RuntimeError("Enable assertions")
d=Q('.92'); beta=Q('.96'); alpha=Q('.36'); m=1/beta-d; B=Q('.5625')/m
a0=Q('.85'); cap=Q('1.42'); Z=Q('1.32'); ell=(Q('.8'),Q('1.2'))
P=10**10
@lru_cache(None)
def w(x):
    assert a0<=x<=cap
    n=x.numerator**9*P**25
    D=x.denominator**9
    l,u=P//2,2*P
    while l+1<u:
        k=(l+u)//2
        if k**25*D<=n: l=k
        else: u=k
    assert l**25*D<=n<u**25*D
    return Q(l,P),Q(u,P)
def R(x,i=0): return d+m*w(x)[i]/x
def F(x,i=0): return d*x+(m/alpha)*w(x)[i]
def T(x): return 1+(Q('.90') if x<1 else Q('.87'))*(min(x,cap)-1)
def down(x): return Q(floor(P*x),P)
def basic():
    assert (m/(Q('1.04044')-d))**25<Q('1.016')**16
    assert (m/(Q('1.04049')-d))**25>Q('1.015')**16
    assert Q('1.297')*Q('1.016')<Q('1.318')
    h=Q('.90')
    assert (1+beta)*R(T(cap))-h>1 and R(cap)>1
    for j in range(850,1000):
        x,y=Q(j,1000),Q(j+1,1000)
        l,u=T(x),T(y)
        derivative=-beta*(1-alpha)*m*h*w(u)[0]/u**2*(F(x)-l)+beta*R(l,1)*(R(x,1)-h)-h*R(u)+h*h
        assert derivative<0
    assert F(Q(1),1)<cap
    assert R(a0,1)<Q('1.056')
    assert w(a0)[0]*ell[0]>Q('.75')
    assert (1-beta)*Q('.75') + Q('.5')/R(a0,1) > Q('.5')
    print("PASS lower tangent for x<1, entry into Section 14 envelope and consumption floor")
# Consumption arrays in Ramsey wages, lattice P. For grid saving j*step/P,
# form the lower threshold cash array at the preceding date.
step=P//50
A=list(range(0,4*P+1,step))
def thresholds(V,x):
    r=beta*R(x,1)
    n,t=r.numerator,10*r.denominator
    S=[[g+t*a*b//(n*(9*b+a)) for g,a,b in zip(A,V[i],V[1-i])] for i in range(2)]
    assert all(min(row)>0 and all(a<b for a,b in zip(row,row[1:])) for row in S)
    return S
def chord(row,m):
    j=bisect_left(row,m)
    if j==0: return m
    if j==len(row): return row[-1]-A[-1]+(m-row[-1])//25
    return m-A[j]+(row[j]-m)*step//(row[j]-row[j-1])
def eval_c(S,x):
    r=R(x)
    p,q=r.numerator,r.denominator
    return [[chord(row,z+p*a//q) for a in A] for row,z in zip(S,(int(P*w(x)[0]*e) for e in ell))]
def forecast(y):
    path=[y]
    for _ in range(100): path.append(down(T(path[-1])))
    V=[[P//2+g//25 for g in A]]*2
    S=thresholds(V,path[-1])
    for x in reversed(path[:-1]):
        V=eval_c(S,x)
        S=thresholds(V,x)
    return S
def test0(S,x,y):
    c=sum(chord(row,int(P*w(x)[0]*e)) for row,e in zip(S,ell))
    return F(x,1)-(1-beta)*R(x)*x-Q(c,2*P)/B-y
def captest():
    x=Z; S=forecast(x)
    for j in range(60):
        if test0(S,cap,x)<0:
            print('PASS forcing x<1.32 in',j+1,'steps')
            return
        l=Q('1.318'); u=cap
        assert test0(S,l,x)<0,(j,x)
        for _ in range(20):
            v=(u+l)/2
            if test0(S,v,x)<0: l=v
            else: u=v
        V=eval_c(S,l)
        x=l
        S=thresholds(V,x)
    raise AssertionError('ceiling')
def G(x): return 1+Q('.023')+d*(x-1)
def step0():
    # For fixed lower forecast and q=0, the saving upper bound grows
    # by at most 1.02 times the increment of x.
    assert R(a0,1)-(1-beta)*d<Q('1.02')
    for j in range(850,1320,4):
        x=Q(j,1000);y=G(x)
        if y>=Z: break
        S=forecast(y)
        assert test0(S,x,y)+Q('.004')*(Q('1.02')-d)<0,(x,y)
    print('PASS x_next < 1.023 + .92*(x-1)')
def tangentcap():
    # Section 14.1 on [1,1.42]. Repeat the tangent and 90-step tests here.
    h=Q('.87')
    for j in range(1000,1420):
        x,y=Q(j,1000),Q(j+1,1000)
        l,u=T(x),T(y)
        derivative=-beta*(1-alpha)*m*h*w(l)[1]/l**2*(F(y,1)-u)+beta*R(u)*(R(y)-h)-h*R(l,1)+h*h
        assert derivative>Q('.001')
    for j in range(1000,1420,2):
        x,y=Q(j,1000),Q(j+2,1000)
        path=[x]
        for _ in range(90): path.append(down(T(path[-1])))
        low=high=ell[0]
        for z in path[-2::-1]:
            inc=w(z)[0]
            rt=R(T(z),1)
            low,high=(down(min(e*inc,(1-beta)*e*inc+10*u*v/((9*v+u)*rt)))
                      for e,u,v in zip(ell,(low,high),(high,low)))
        assert F(y,1)-(1-beta)*R(y)*y-(low+high)/(2*B)<cap
    print('PASS Section 14.1 tangent on [1,1.42] and entry cap')


from bisect import bisect_right
from math import ceil
H=100
unit=P//400
J=1240
C=range(0,2400*unit+1,unit)
assert C[J]<P*a0*B*ell[0] and C[J]/Q(".838") < P*Q("1.015")*B*ell[0]

def upper(D,x):
    # Upper cash m and upper successor thresholds D. At D[j] true
    # saving is at least j*unit. Move back to m using the .96 slope.
    r=R(x,1)
    rn,rd=r.numerator,r.denominator
    b=beta*R(x)
    z,t=10*b.denominator,b.numerator
    ans=[]
    for e,row in zip(ell,D):
        inc=ceil(P*e*w(x)[1])
        v=[]
        for a in C:
            m=inc+(a*rn+rd-1)//rd
            j=bisect_right(row,m)
            y=(j-1)*unit if j else 0
            if 0<j<len(C): y=max(y,j*unit-(24*(row[j]-m)+24)//25)
            v.append(m-y)
        ans.append(v)
    return [list(accumulate([a+(z*u*v+t*(9*v+u)-1)//(t*(9*v+u)) for a,u,v in zip(C,ans[i],ans[1-i])],max)) for i in range(2)]
def anchor(x):
    # Dummy first threshold forces y=0 at every grid cash, so the
    # first pass consumes all cash, an unconditional upper bound.
    D=[[20*P]*len(C)]*2
    for _ in range(170): D=upper(D,x)
    return D
def past(D):
    # Scaled-down artificial history .838 times stationary wealth. Use
    # terminal stationary stock <=1.016, actual stock >=1.015.
    r=R(Q('1.015')); W=w(Q('1.015'))[0]
    return [[max(0,bisect_right(row,int(e*W*P+r*a/Q('.838')))-1)*838//1000 for a in C[:J+1]] for row,e in zip(D,ell)]
def qlaw(universal,pre):
    # Carry numerators exactly. After k transitions denominator=2*10**k.
    pair=[[min(h,l) for h,l in zip(pr,ur)] for pr,ur in zip(pre,universal)]
    laws=[{0:1}]*2
    for _ in range(H):
        new=[{},{}]
        for i in range(2):
            for k,v in laws[i].items():
                a=pair[i][k]
                for j in range(2): new[j][a]=new[j].get(a,0)+v*(9 if i==j else 1)
        laws=new
    return laws
def residual(S,x,y,laws):
    mass=2*10**H
    cash=wealth=0
    r=R(x);rn,rd=r.numerator,r.denominator
    for row,e,law in zip(S,ell,laws):
        inc=int(P*e*w(x)[0])
        for k,p in law.items():
            wealth+=p*C[k]
            cash+=p*chord(row,inc+rn*C[k]//rd)
    return F(x,1)-Q(cash,P*mass)/B-(1-beta)*r*(x-Q(wealth,P*mass)/B)-y
def rule(z,x,D):
    r=R(x)
    rn,rd=r.numerator,r.denominator
    both=[]
    for row,e in zip(D,ell):
        inc=int(P*e*w(x)[0])
        both.append([min(J,max(0,bisect_right(row,inc+a*rn//rd)-1)) for a in C[:J+1]])
    return both

def globalrule(base,G):
    # On [x,u], generate a lower saving map at current stock x using
    # the pointwise upper future path from u. Keep both prefix minima.
    seq=[]
    for j in range(850,1320,10):
        x=Q(j,1000);u=x+Q('.01')
        z=[]
        for k in range(60):
            u=min(Z,down(G(u))+Q(1,P))
            if u==Z:break
            z.append(u)
        D=base
        for y in reversed(z):D=upper(D,y)
        seq.append(rule(z,x,D))
        if j==990: low=[list(map(min,zip(*(r[i] for r in seq)))) for i in range(2)]
    return low,[list(map(min,zip(*(r[i] for r in seq)))) for i in range(2)]



def step1():
    pre=past(anchor(Q('1.016')))
    low,allx=globalrule(anchor(Z),G)
    laws_low,laws_high=qlaw(low,pre),qlaw(allx,pre)
    for j in range(850,1320,2):
        x=Q(j,1000)
        y=(Q('1.018') if x<1 else Q('1.019'))+d*(x-1)
        if y>=Z:break
        laws=laws_low if x<1 else laws_high
        err=residual(forecast(y),x,y,laws)+Q('.002')*(R(x,1)-(2-beta)*d)
        
        assert err<0,(j,err)
    print('PASS x_next < 1.018 (below 1) or 1.019 (above) + .92*(x-1)')
if __name__=='__main__':
    basic()
    tangentcap()
    captest()
    step0()
    step1()
