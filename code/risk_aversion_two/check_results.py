"""Separate exact aggregation and price coverage test."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
if not __debug__: raise RuntimeError('Assertions are required')
P=10**12
rad=1680000000
half=80000000
E=[0,4,8,16,32,64]
def log(tag):
    return [x.split() for x in Path('results/'+tag+'.txt').read_text().splitlines() if x.strip()]
def hx(x):
    return Q.from_float(float.fromhex(x))
def verify_column(pairs,start,end):
    # Ordered traversal, expecting an exact partition up to endpoint pads.
    assert pairs and pairs[0][0]<=start and end<=pairs[-1][1]
    for x,y in pairs:
        assert x<y
    for (x,y),(a,b) in zip(pairs,pairs[1:]):
        assert x<a<=y<b
def band(k):
    label=str(k)
    (a,b,p),*r=[list(map(int,s.split())) for s in Path('bands/'+label).read_text().splitlines()]
    assert (a,b,p)==[(924,1000,38000000),(1000,1085,35000000),(861,924,38000000),(1084,1180,32000000)][k-1]
    assert len(r)==97
    for t,(lo,hi) in enumerate(r):
        z=Q(93,100)**t*10**6
        assert lo==min(a-1000,0)*z//1-1800000
        assert hi==1800000-(min(0,1000-b)*z//1)
    def span(t):
        i,j=r[min(t,96)]
        return (1+Q(i,10**9),1+Q(j,10**9))
    d=log('dynamicB'+label)
    assert {int(v[1]) for v in d if v[0]=='date'}==set(E+[-1,96])
    assert {int(v[1]) for v in d if v[0]=='law'}==set(E+[-1])
    assert all(int(v[-1])>=0 for v in d)
    d=log('derivativeB'+label)
    assert d[-1][-1]=='pass.'
    by=defaultdict(list)
    for v in d:
        if v[0]=='price':by[int(v[1])].append((hx(v[2]),hx(v[3])))
    for t in range(1,97):
        verify_column(by[t],*span(t))
    z=log('initialB'+label)
    B=next(Q(v[-1]) for v in z if v[0]=='Initial')
    mu=max(Q(v[5]) for v in z if v[0]=='date')
    assert B<=[Q('.0'),Q('15.088'),Q('13.839'),Q('16.907'),Q('14.026')][k]
    assert mu<=[0,Q('.230'),Q('.249'),Q('.236'),Q('.249')][k]
    axes=defaultdict(list)
    rows=log('globalB'+label)
    for v in rows:
        if v[0] in ['x','y']:axes[int(v[1]),v[0]].append((hx(v[3]),hx(v[4])))
    count=0
    for t in E:
        x,y=axes[t,'x'],axes[t,'y'][::-1]
        for u in range(t, {0:4,4:8,8:16,16:32,32:64,64:97}[t]):
            verify_column(x,*span(u))
            ymin=Q(min(a,965),1000)
            if k==3:ymin=max(ymin,(1-Q('.11')*Q('.94')**u)/Q('1.036'))
            ymax=Q('1.164') if k==3 and t==0 else Q('1.229')
            verify_column(y,ymin,ymax)
        count+=len(x)*len(y)
    gB=[v for v in rows if v[0]=='epoch']
    ra=log('globalA'+label)
    gA=[v for v in ra if v[0]=='date']
    assert len(gB)==len(gA)==6
    assert [(v[3],v[5]) for v in gB]==[(v[1],v[2]) for v in ra if v[0]=='K']
    ca=max(Q(v[3])+Q('1e-6') for v in gA)
    cb=max(Q(int(v[-1]),10**10) for v in gB)
    assert ca<Q([689,658,983,958][k-1],1000)
    assert cb<Q([653,608,903,849][k-1],1000)
    for direct in [True,False]:
        rho,delta=(100000000,0) if direct else (210000000,half)
        lim=Q(3456,10000)*rad*(rad-rho)-B*delta**2-mu*rad**2
        target=[950,760,890,760] if direct else [381,220,280,215]
        assert lim>Q(target[k-1],10000)*rad**2
        print('band',k,'direct' if direct else 'mesh','normalized lower margin >',lim*10**9//rad**2,'billionths')
    print('band',k,'global shares <=',ca,cb,'B rectangles',count)
    return (a*10**9,b*10**9,[(1000*i,1000*j) for i,j in r])
def centers():
    bands=[band(k) for k in range(1,5)]
    print('All dated and global B price intervals covered, including the frozen tails.')
    prev=None
    for group,file,n in [('direct','example',4),('center','mesh',993),('mid','mid',992)]:
        rows=Path('w1/'+file+'.txt').read_text().splitlines()
        assert len(rows)==n
        arr=[]
        for j,s in enumerate(rows):
            v=list(map(int,s.split()))
            assert len(v)==900
            start=P+v[0]
            if group=='direct':
                A=[105,95,110,90][j]
                assert (start-1)**16*A**25<P**16*100**25<(start+1)**16*A**25
            else:
                assert start==861600000000+320000000*j+160000000*(group=='mid')
            arr.append(start)
            for a,b,r in bands:
                if group=='direct' and not (a<start<b):continue
                if group!='direct' and not (a<=start<=b):continue
                for t in range(1,901):
                    z=v[t] if t<900 else 0
                    lo,hi=r[min(t,96)]
                    assert lo+rad<=z<=hi-rad
                if group!='direct':cells.append((max(a,start-half),min(b,start+half)))
        A=log(group+'A')
        B=[v for v in log(group+'B') if v[0]=='row']
        assert len(A)==len(B)==n
        bound=100000000 if group=='direct' else 210000000
        for i,(u,v) in enumerate(zip(A,B)):
            assert int(u[0])==i+1 and int(v[1])==i and int(v[3])==arr[i]
            assert 0<int(v[5])<bound and Q(u[8])*P+1<bound
            assert (Q(u[3])*P+1)**2+(Q('4.4')*(Q(u[6])*P+1))**2 < bound**2
        print(group,n,'max A (up to 1e-12)',max(Q(u[8])*P//1+2 for u in A),'max B',max(int(v[5]) for v in B),'trillionths')
    start,end=sorted(cells)[0]
    for a,b in sorted(cells)[1:]:
        assert a<=end
        end=max(end,b)
    for pct in (5,10):
        assert start**16*(100+pct)**25<=P**16*100**25<=end**16*(100-pct)**25
    print('Verified scale union in trillionths',start,end)
    print('PASS 1.05, [0.95,1.05], [0.90,1.10]')
cells=[]
centers()

