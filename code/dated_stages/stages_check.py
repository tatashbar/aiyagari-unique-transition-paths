"""Exact integer verification of the log comparison through date 54."""
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_right
if not __debug__: raise SystemExit('Enable assertions')
root=Path(__file__).parent/'moving_paths'
D=10**5
M=10**10
def prices(t):
    if t<8: return 105300,94700,86000
    if t<17: return 104650,97300,92700
    if t<55: return 104352,98615,96200
    return 104182,99384,98300
def read(t):
    p='low%d.txt'%t if t<55 else 'box.txt'
    x,l,h,L,H=zip(*(map(int,row.split()) for row in (root/p).read_text().splitlines()))
    assert len(x)==3651 and x[0]==0 and x[-1]==120*M and all(a<b for a,b in zip(x,x[1:]))
    for f in l,h:
        assert f[0]>0 and all(a<=b for a,b in zip(f,f[1:]))
    return x,l,h,L,H
X,l,h,L,H=read(55)
assert (Q('1.048')*Q('.12049')/Q('.12044')/2)**25*(Q('1.133')/Q('.86'))**41<1
for t in range(54,0,-1):
    R,w,x=prices(t)
    r,_,_=prices(t+1)
    assert (Q(R,D)-Q('.92'))**25*Q(x,D)**16>Q('.12049')**25
    assert Q(w,D)**25<Q(x,D)**9 and 1-Q('.13')*Q('.9')**t>=Q(x,D)*Q('1.016')
    u,f,g,v,z=read(t)
    assert (X,L,H)==(u,v,z)
    if t not in [7,16,54]:
        assert all(a<=b for a,b in zip(f,l)) and all(a<=b for a,b in zip(g,h))
    for i,curr in enumerate([f,g]):
        p=9-8*i
        for b,c in zip(X,curr):
            s=R*b+w*((8+4*i)*(M//10))-D*c
            assert s>=0,(t,i,b,c)
            if s>=120*M*D:
                d=25*D*D
                a=l[-1]*d+r*(s-120*M*D)
                b1=h[-1]*d+r*(s-120*M*D)
            else:
                j=bisect_right(X,s//D)-1
                d=(X[j+1]-X[j])*D
                rem=s-X[j]*D
                a=l[j]*d+(l[j+1]-l[j])*rem
                b1=h[j]*d+(h[j+1]-h[j])*rem
            assert 24*r*c*d*(p*b1+(10-p)*a)<=250*D*a*b1,(t,i,b,c)
    l,h=f,g
    print('date',t,'inequalities',2*len(X),'passed')

# Price-weight bounds and the squared residual multiplier comparison.
for l,u,m,M,k,D0 in [('.86','1.133','.062','.104','.981',64),
                     ('.983','1.202','.056','.084','.996',256)]:
    l,u,m,M,k=map(Q,(l,u,m,M,k))
    assert (Q('.64')*Q('.12044'))**25>m**25*u**41
    assert (Q('.64')*Q('.12049')*Q('1.048'))**25<M**25*l**41
    assert (M+m)**2<4*m*M*(1-k)**2*D0**2
