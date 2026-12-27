"""Rational verification of an undiscounted comparison at log utility.
Only the endpoint policy tables, return bracket, support and upper-tail
bound are inputs from Paper 2, Version 1.2. No iteration error is assumed.
"""
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
if not __debug__: raise SystemExit("Enable assertions.")
base=Path(__file__).resolve().parent
source=base.parent/'paper2_inputs/annual'
def table(n):
    with (source/('R%d.txt'%n)).open() as f:
        return tuple(zip(*(tuple(map(F,line.split())) for line in f)))
A,B=map(table,[104044,104049])
K=[tuple(F(int(n),10**12) for n in row.split()) for row in (base/'onek.txt').read_text().splitlines()]
assert len(K)==14000 and all(len(z)==2 and min(z)>0 for z in K)
R,T=F('1.04044'),F('1.04049')
h,m,tau=F('.96'),F('.042'),F('.95')
e,E=[F('.64')*(x-F('.92')) for x in (R,T)]
y=[F('.8'),F('1.2')]
def evalrow(Z,j,x):
    a=Z[0];b=Z[j]
    i=bisect_right(a,x)-1
    assert a[i]<=x<=a[i+1]
    return b[i]+(b[i+1]-b[i])*(x-a[i])/(a[i+1]-a[i])
@lru_cache(None)
def bounds(i,x):
    sl=R*x+y[i]-evalrow(A,i+3,x)
    su=T*x+y[i]-evalrow(B,i+1,x)
    assert 0<=sl<=su<=140
    return sl,su,R*x+y[i]-su,T*x+y[i]-sl
def product(a,b,c,d):
    vals=a*c,a*d,b*c,b*d
    return min(vals),max(vals)
def test(i,j):
    a,b=F(j,100),F(j+1,100)
    s,t,c,_=bounds(i,a)
    u,v,_,d=bounds(i,b)
    assert 0<c<=d
    H,J=1+m*a,1+m*b
    L,U=product(u-b,t-a,m/J,m/H)
    L,U=1+L,1+U
    M,N=F('.36')*y[i]-E*b,F('.36')*y[i]-e*a
    tl,tu=product(h*e*c,h*E*d,1-tau*d/H,1-tau*c/J)
    p=F(9-8*i,10)
    k=K[j][i]
    if i==j==0:
        assert h*T*d*(p/bounds(0,0)[2]+(1-p)/bounds(1,0)[2])<1
        C=R**2*(h-k)
        r,w=product(h*R,h*T,M,N)
        D=0
    else:
        low=max(0,(s*100).__ceil__()-1)
        high=min(13999,(v*100).__floor__())
        kl,kh=(min(z[q] for z in K[low:high+1]) for q in (0,1))
        f=max(1,bounds(1,s)[2]/bounds(0,v)[3])
        g=bounds(1,v)[3]/bounds(0,s)[2]
        assert f<=g
        l=max(f,min(g,kh/kl))
        P=(p*l*l*kl+(1-p)*kh)/(h*(p*l+1-p))**2
        assert U>=L>h
        C=R**2*(h*P/(1+P)-(U-h)**2/(4*L*(1+P))-k)
        r,w=product(R,T,M,N)
        r,w=product(r,w,(h*(1+2*P)-U)/(2*(1+P)),(h*(1+2*P)-L)/(2*(1+P)))
        D=U*max(M*M,N*N)/(4*(1+P))
    assert C>0,(i,j,float(C))
    target=F('.18')+F('.025')*a+10000*(j>=3980)
    charge=J/c**2*(max((tl+r)**2,(tu+w)**2)/(4*C)+D)
    assert charge<target,(i,j,float(C),float(charge),float(target))
    return C,target-charge
if __name__=='__main__':
    vals=[test(i,j) for i in range(2) for j in range(14000)]
    assert F('.18')+F('.025')*F('4.68')+10000*F('105e-9')<h*tau*F('.36')
    assert F('.5625')/(R-F('.92'))<F('4.68')
    print('PASS 28000 bins. Lower bounds in units of 1e-12 for C and unused charge:')
    print(*(min(row)*10**12//1 for row in zip(*vals)))
