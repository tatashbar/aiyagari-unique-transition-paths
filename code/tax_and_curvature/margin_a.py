"""Integer radical enclosures on a 10^-50 grid."""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
N=10**50
def root(x,n=2):
    assert x>=0
    y=x*N**n
    if n==2:lo=isqrt(y//1)
    else:
        lo,hi=0,3*N
        while hi-lo>1:
            m=(hi+lo)//2
            if m**n>y:hi=m
            else:lo=m
    assert lo**n<=y<(lo+1)**n
    return F(lo,N),F(lo+1,N)
def show(a,b,p=25):
    return f"[{a*10**p//1},{-(-b*10**p//1)}]e-{p}"
epsilon=F('.0001')
for g,fee,cost,q,r,R in [(2,'.24688180','13.88148673','.998739','1.039','1.03902'),(3,'.30142839','20.34032090','.99864','1.03733','1.03736')]:
    f,c,q,r,R=map(F,(fee,cost,q,r,R))
    h=F('.3456')-f
    a,b=root(h/c)
    def radius(t,upper):
        s=root(1+t*t)[not upper]
        m=root(1-q*q)[upper]
        return epsilon/(F('1.04')*(110*t+76*s/m)+F('6.001')*F('1.52')*s)
    d,D=radius(b,False),radius(a,True)
    l,u=d*a,D*b
    print('gamma',g,'D',show(d,D),'theta',show(l,u))
    print('A_min',show(root(1/(1+u)**16,25)[0],root(1/(1+l)**16,25)[1]))
    print('A_max',show(root(1/(1-l)**16,25)[0],root(1/(1-u)**16,25)[1]))
    r-=F('1e-8');R+=F('1e-8')
    assert F('.96')/r**(g-1)<min(q/R,F('.964'))**g
    assert D**2+u**2<F('1e-14')
    assert F('.401')/F('.036')<F('11.14') and F('.401')**2<(1-F('.964')**2)*F('1.52')**2
    assert F('8.8')+F('6.001')*F('11.14')<76
    t=epsilon/F('.79')
    assert ((1-t)**(-g)-1)/(g*t)<1+F(1,1000*(g-1))
    assert (1-(1+t)**(-g))/(g*t)>1-F(1,1000*(g-1))
    assert F('.998')*(1+F('1e-8'))*((1+t)/(1-t))**g<1
    print('gain term',show(h*d*d,h*D*D,30))
    print('A   cost term    margin (formal extension only outside interval)')
    for x in ('.90','.95','.99','.999999999','1','1.000000001','1.01','1.05','1.10'):
        A=F(x)
        i,j=root(1/A**25,16)
        m,n=sorted([c*(i-1)**2,c*(j-1)**2])
        if A==1:m=n=0
        print(x,show(m,n,25),show(h*d*d-n,h*D*D-m,25))
