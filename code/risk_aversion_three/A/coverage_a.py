"""Independent rational checks of the logged price rectangles and constants.
Run python3 coverage_a.py LOG DATA where DATA contains band and the tables.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit('Enable assertions')
log, folder=map(Path,sys.argv[1:])
(s0,s1,p),*rows=[list(map(int,line.split())) for line in (folder/'band').read_text().splitlines()]
assert len(rows)==97 and 947<=s0<=s1<=1180 and 0<p<10**9
B=[(1+Q(l,10**9),1+Q(h,10**9)) for l,h in rows]
assert B[0][0]<=Q(s0,1000)<=Q(s1,1000)<=B[0][1]
assert all(Q('.8')<l<=h<Q('1.22') for l,h in B)
# sigma = stationary stock / Ramsey stock. 1 <= z <= 1.42.
m=Q(73,600)
assert Q('1.057')**16<(m/Q('.11736'))**25<(m/Q('.11733'))**25<Q('1.059')**16
assert Q(s0,1000)*Q('1.057')>1 and Q(s1,1000)*Q('1.059')<Q('1.25')
assert Q('.944')*Q('1.059')<1 and Q('1.343')**16>Q('1.42')**16*(Q('.11736')/m)**25
for a,b in [(800,783),(974,954),(990,969),(1035,1008)]:
    assert Q('.944')**9*a**25>b**25
# Cash and slack constants.
assert Q('.11733')**25>Q('.097')**25*Q('1.343')**16
assert (1-Q('.024'))**3*Q('1.017')**2>Q('.96')
assert Q('1.2')**25*Q('1.343')**9<Q('1.34')**25
assert Q('1.34')**3<Q('1.36')**3*Q('.96')
assert Q('.783')-Q('.024')*Q('1.34')>Q('.76')*Q('.976')
assert Q('1.36')/Q('.76')<Q('1.8')
assert Q('1.04')*Q('.011')*Q('.976')/Q('.024')*Q('1.2')<1-Q('.37')
for z in (Q('.1'),Q('.9')):
    assert (1-z+z*Q('1.38')**4)**3<Q('1.04')**3*(1-z+z*Q('1.38')**3)**4
assert Q('.41')**61/Q('.59') < Q('1e-21')
assert Q('.60')**105/Q('.40') < Q('1e-21')
def exact(s):
    return Q.from_float(float.fromhex(s))
dates=[0,4,8,16,32,64,96,96]
kt=5500
lines=iter(log.read_text().splitlines())
for j,dk in enumerate((70,55,40,26,12,6,0)):
    E,end=dates[j:j+2]
    lo=min(l for l,h in B[E:end+1])
    hi=max(h for l,h in B[E:end+1])
    record=next(lines).split()
    maximum=0
    cells=0
    right=lo
    for i in range(2):
        assert record[:3]==['x',str(E),str(i)]
        l,h=map(exact,record[3:])
        assert l<=right<h
        right=h
        edge=Q('.944')-h
        n=0
        record=next(lines).split()
        while record[0]=='v':
            assert record[1:3]==[str(E),str(i)]
            a,b=map(exact,record[3:5])
            assert a<=edge<b and not a<0<b
            assert int(record[5])==(9990 if b<Q('.035') else 10015 if b<Q('.16') else 10060)
            edge=b
            assert 0<=int(record[6])<10**9
            maximum=max(maximum,int(record[6]))
            record=next(lines).split()
            n+=1
        assert n>0 and edge>=Q('1.343')-l
        cells+=n
    assert right>=hi
    assert record[:8]==['epoch',str(E),'k',str(kt),'dk',str(dk),'upper/1e9',str(maximum)]
    kt+=dk*(end-E)
    assert 0<kt<11000
    print('PASS',E,cells,'rectangles, upper/1e9',maximum)
assert kt==7312 and not list(lines)
