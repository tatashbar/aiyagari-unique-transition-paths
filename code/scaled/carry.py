"""Exact verification of the pathwise wealth comparison."""
from bisect import bisect_right
from pathlib import Path
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent
S=10**14
def read(rate):
    rows=[list(map(lambda x:int(x.replace('.','')),line.split())) for line in (root/f'R{rate}.txt').read_text().splitlines()]
    return list(zip(*rows))
A,B=map(read,[104044,104049])
def interp(table,col,x,roundup=False):
    a,c=table[0],table[col]
    j=bisect_right(a,x)-1
    assert 0<=j<len(a)-1
    width=a[j+1]-a[j]
    return c[j]+((x-a[j])*(c[j+1]-c[j])+roundup*(width-1))//width
L=list(map(int,(root/'prop.txt').read_text().split()))
assert len(L)==14000 and min(L)>0 and L==sorted(L)
assert F('.105')*L[-1]/10000<=40
# use secants instead of derivatives for the low endpoint
def price(x):
    low=10**15//2
    high=3*low
    while high-low>1:
        m=(low+high)//2
        if F(m,10**15)**25<x**9:low=m
        else:high=m
    return F(low,10**15),F(high,10**15)
xl,xh=F('.9'),F('1.1')
assert F('.12049')*(price(xl)[1]/xl-1)/(1-xl)<F('.085')
assert F('1.2')*(1-price(xl)[0])/(1-xl)<F('.45')
assert F('.8')*(price(xh)[0]-1)/(xh-1)>F('.27')
assert F('.96')*F('1.04049')<F('.998871')
for n,m in enumerate(L):
    left=n*(S//100)
    x=left+S//100
    assert 5*x*10000<=2*S*m
    W=m*(105*S//10**7)
    q=F(24,25)*max(F('.45'),F(85*(x+W)-270*S,1000*S))
    for i in range(2):
        y=(4+2*i)*S//5
        j=max(0,(104044*left//100000+y-interp(A,3+i,left,True))//(S//100))
        low=interp(B,1+i,x+W)-(x+W+19999)//20000
        high=interp(A,3+i,x,True)+(x+19999)//20000
        D=min(F('.998871'),F('1.04049')-F(low-high,W))
        assert 0<D<1
        assert L[j]**2>=(D*m)**2+10**8*(q*q*100/71+F(961,29)),(n,i,j)
assert F('.105')*L[0]/10000<=28
print('PASS 28,000 pathwise wealth bounds, cap 28 at zero')
