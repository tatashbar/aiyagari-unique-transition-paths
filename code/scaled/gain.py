"""Exact finite tests for the one-sided savings gain."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('enable assertions')
beta=F('.96')
g=F('3.10')
L=F('1.08')
R=F('1.04044')
assert F('.04')*(R/(R-1)+F('.2')*R/(R-F('.8'))) < F('1.064')
low,high,umax=F('.72'),F('.77'),F('1.0495')
for p,y,floor in [(9,F('.768'),low),(1,F('1.152'),high)]:
    assert F('.04')*y+10/((p/low+(10-p)/high)*umax)>floor
rmin=F('1.033')
assert (F('.12044')/(rmin-F('.92')))**25 > F('1.1')**16
assert F('1.04')**25 > F('1.1')**9
assert F('.04')*F('1.04')*(rmin/(rmin-1)+F('.2')*rmin/(rmin-F('.8'))) < F('1.36')
assert F('.04')*F('.384')/(1-F('.8')/F('1.016')/umax)>F('.056')
assert F('.09')/6 < F('.016')
for a,dif in [(50,'.016'),(180,'.006')]:
    assert F('.056')>F(dif)*(F('1.36')+F('.042')*a)
print('PASS residual floors and successor labor ratios')
assert F('.72')/(beta*F('1.0495'))>F('.71')
assert F('.8')<beta*R
assert F('.9')**9>(F('.768')/F('.8'))**25
assert (F('.12049')/(F('1.0495')-F('.92')))**25 < F('.9')**16
def V(u):return F('.09')*(u/(1+u/10))**2
assert (1+V(F('.32')/F('.72')))/(beta+1+V(F('.32')/F('.72'))) < F('.52')
def powers(x):
    lo=10**8;hi=2*lo
    while hi-lo>1:
        m=(lo+hi)//2
        if F(m,10**8)**25*x**16<=1:lo=m
        else:hi=m
    l,h=F(lo,10**8),F(hi,10**8)
    assert l**25*x**16<=1<h**25*x**16
    return l,h
xs=[F(j,1000) for j in range(900,1001)]
pows=list(map(powers,xs))
worst=0
for i in range(100):
    r=F('.92')+F('.12044')*pows[i+1][0]
    e=F('.12049')*F('.64')*pows[i][1]/xs[i]
    f=F('.36')*pows[i][1]
    for theta in (F('.04'),F('.52')):
        a=1-theta
        b=L*(a*e/r+theta*F('1.2')*f/(r*F('.71')))
        worst=max(worst,33*(a*a/32+b*b/g**2))
        a=(1-theta)*(1+V(F('.32')/L))/(beta*r)
        b=theta*F('1.2')*f/r+(1-theta)*(1+V(F('.32')/F('.72')))*e*F('1.064')/(beta*r*r)
        worst=max(worst,33*(a*a/32+b*b/g**2))
assert worst<1
u=F('.344')/F('.72')
assert F('.768')*F('1.5')>F('1.064')
assert F('1.064')-F('.768') < F('.32')
assert (1+V(u))/(beta+1+V(u)) <= F('.52')
assert F('.52')*(1+V(u))+F('.48')*F('.1')*(1+u)**2 < F('.65')
assert F('.4')*F('.65') < F('.32')*(beta+F('.65')-F('.8')/R)
print('PASS saving gain 3.10, maximum 33(a^2/32+b^2/3.10^2) <', (worst*10**9//1+1),'/10^9')
