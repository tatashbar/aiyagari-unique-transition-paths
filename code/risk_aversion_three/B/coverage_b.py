"""Exact-rational coverage of logged curvature-three stock rectangles."""
import sys
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise SystemExit('Enable assertions')
log,folder=map(Path,sys.argv[1:])
epochs=[0,4,8,16,32,64,96]
deltas=[70,55,40,26,12,6,0]
(a,b,p),*rows=[list(map(int,s.split())) for s in (folder/'band').read_text().splitlines()]
assert len(rows)==97 and (a,b)==(984,1016)
bands=[(1+Q(l,10**9),1+Q(h,10**9)) for l,h in rows]
assert bands[0][0]<=Q(a,1000)<=Q(b,1000)<=bands[0][1]
assert all(Q('.97')<=l<h<=Q('1.03') for l,h in bands)
lo,hi=Q('.11734767519'),Q('.11734767801')
low,high=Q('.944'),Q('1.343')
beta=Q('.96')
m=Q(73,600)
assert lo<Q('.1173476752')<Q('.1173476780')<hi
# sigma=Kstar/K_R. Conditional on the 1..1.42 corridor.
assert (1/low)**16>(m/lo)**25 and (Q('1.42')/high)**16<(m/hi)**25
assert Q(a,1000)**16*(m/hi)**25>1 and Q(b,1000)**16*(m/lo)**25<Q('1.25')**16
assert 0<p<50000000
assert lo**25 > Q(".116")**25*max(t[1] for t in bands)**16
assert (1-Q(p,10**9))**3*Q("1.036")**2>beta
# Floors and affine lines in stationary-wage units.
assert lo**25>(Q('1.017')-Q('.92'))**25*high**16
assert Q('.976')**3*Q('1.017')**2>=beta
for ram,stat in [('.8','.783'),('.99','.969'),('.974','.954'),('1.035','1.008')]:
    assert Q(ram)**25*low**9>Q(stat)**25
assert Q('1.2')**25*high**9<Q('1.34')**25
assert Q('.783')-Q('.024')*Q('1.34')>=Q('.976')*Q('.76')
assert Q('1.34')**3<beta*Q('1.36')**3
rat=Q('1.36')/Q('.76')
assert Q(2,3)*rat<Q('1.2') and rat**2/3<Q('1.08')
# (1-t)(1+1.2t+1.08t^2) = 1+.2t-.12t^2-1.08t^3 <=1.2
assert Q('1.04')*Q('.011')*Q('.976')/Q('.024')*Q('1.2')<Q('.63')
for u in (Q('.9'),Q('.1')):
    J=Q('1.38')
    assert (1-u+u*J**4)**3<Q('1.04')**3*(1-u+u*J**3)**4
assert Q('.41')**69/Q('.59')<Q('1e-21')
assert Q('.52')**88/Q('.48')<Q('2e-21')
print('PASS stationary conversion, growth and slack bounds')
boxes={e:[] for e in epochs}
done=[]
def rat(s):return Q.from_float(float.fromhex(s))
for line in log.read_text().splitlines():
    kind,e,*rest=line.split()
    e=int(e)
    if kind=='x':
        idx,l,h=rest
        assert int(idx)==len(boxes[e])
        boxes[e].append((rat(l),rat(h),[]))
    elif kind=='v':
        ix,j,l,h,charge=rest
        assert abs(int(j))<=400 and 0<=int(charge)<10**9
        boxes[e][int(ix)][2].append((rat(l),rat(h),int(charge)))
    else:
        assert kind=='epoch' and rest[0]=='k' and rest[2]=='dk' and rest[-2]=='upper/1e9'
        assert int(rest[-1])==max(c for _,_,s in boxes[e] for _,_,c in s)
        done.append((e,int(rest[1]),int(rest[3])))
assert [v[0] for v in done]==epochs
k=5500
for (e,K,dk),n,change in zip(done,epochs[1:]+[96],deltas):
    assert k==K and dk==change
    k+=(n-e)*dk
    assert 0<k<11000
    bh=bands[e:n+1]
    assert boxes[e][0][0]<=min(l for l,_ in bh)
    assert boxes[e][-1][1]>=max(h for _,h in bh)
    prev=boxes[e][0][0]
    for l,h,cells in boxes[e]:
        assert l<=prev<h and l<h
        prev=h
        z=low-h
        for v,w,c in cells:
            assert v<=z and v<w and v*w>=0
            assert Q('.59')<l+v<h+w<Q('1.41')
            assert max(abs(v),abs(w))<Q('.52')*l
            z=max(z,w)
        assert z>=high-l
    print('PASS epoch',e,'rectangles',sum(len(t) for _,_,t in boxes[e]))
