"""Exact static comparison tests and coverage of the price square."""
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_right as bis
if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
here=Path(__file__).resolve().parent
def rows(name,unit):
    return [tuple(Q(int(x),unit) for x in s.split()) for s in (here/name).read_text().splitlines()]
table=rows('box.txt',10**10)
assert all(len(r)==5 for r in table)
a,*rules=zip(*table)
assert a[0]==0 and a[-1]==120 and all(x<y for x,y in zip(a,a[1:]))
for c in rules:
    assert min(c)>0 and all(x<=y for x,y in zip(c,c[1:]))
def interp(s,c):
    assert s>=0
    j=bis(a,s)-1
    if j==len(a)-1:
        return c[j]+Q('.04')*Q('1.04182')*(s-a[j])
    return c[j]+(s-a[j])*(c[j+1]-c[j])/(a[j+1]-a[j])
beta=Q('.96')
for side,(r,w) in enumerate([(Q('1.04182'),Q('.99384')),(Q('1.031'),Q('1.046'))]):
    l,h=rules[2*side:2*side+2]
    for i,c in enumerate((l,h)):
        p=Q(9-8*i,10)
        end=w*Q(4+2*i,5)
        def poly(y,u,v):
            return beta*r*y*(p*v+(1-p)*u)-u*v
        if side==0:
            for wealth,t in zip(a,c):
                s=r*wealth+end-t
                assert s>=0 and poly(t,interp(s,l),interp(s,h))<=0
        else:
            for x,y,u,v in zip(a,a[1:],c,c[1:]):
                z0=r*x+end-u
                z1=r*y+end-v
                assert z0<=z1<=120
                if z1<=0:
                    continue
                assert z1>z0
                def point(s):
                    return (u+(v-u)*(s-z0)/(z1-z0),interp(s,l),interp(s,h))
                start=max(z0,0)
                while start<z1:
                    stop=min(a[bis(a,start)],z1)
                    P,Q1=point(start),point(stop)
                    A=poly(*P)
                    C=poly(*Q1)
                    B=poly(*(x+y for x,y in zip(P,Q1)))-A-C
                    assert min(A,C)>=0 and (B>=0 or B*B<=4*A*C)
                    start=stop
print('PASS household bounds at',len(a),'knots')
cells=rows('fee.txt',10**6)
assert len(cells)==27 and all(len(r)==48 and max(map(abs,r))<10 for r in cells)
axis=sorted({y for r in cells for y in r[:4]})
assert axis[0]==Q('.983') and axis[-1]==Q('1.133')
for x,X in zip(axis,axis[1:]):
    for z,Z in zip(axis,axis[1:]):
        assert any(a<=x<X<=b and c<=z<Z<=d for a,b,c,d,*_ in cells)
assert Q('.99384')**25<axis[0]**9<axis[-1]**9<Q('1.046')**25
assert Q('.12049')**25<Q('.12182')**25*axis[0]**16
assert Q('.12044')**25>Q('.111')**25*axis[-1]**16
assert Q('.5625')/Q('.12044')<Q('4.671')
assert (beta*Q('1.04182'))**3*beta<Q('.99')
assert Q('.04')*Q('1.04182')/Q('.049')<2
assert Q('.04')*(Q('1.046')*Q('1.2')+Q('1.046')/Q('.031')+Q('.2')*Q('1.046')*Q('.8')/Q('.231'))<2
worst=0
for x,X,z,Z,t,k,*w in cells:
    assert x<X and z<Z and t>0 and k>0
    total=Q('4.671')*X*k
    for j,p in enumerate([Q('.9'),Q('.1')]):
        offset=21*j
        total+=max(p*w[i+1]+(1-p)*w[i+2] for i in range(offset,offset+21,3))/2
    worst=max(worst,total)
assert worst<Q('.981')
print('PASS 27 closed price cells. Maximum averaged bound =',worst)
m=Q(73,600)
assert (Q('.9996')/Q('.983'))**16*(Q('.12044')/m)**25>1
assert (Q('1.15')/Q('1.133'))**16*(Q('.12049')/m)**25<1
print('PASS conversion from critical to stationary units')
