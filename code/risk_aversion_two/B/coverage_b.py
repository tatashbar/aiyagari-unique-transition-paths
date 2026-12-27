"""Run python3 coverage_b.py global_b.txt DATA where DATA holds band,dE,qE.
Use exact rationals including for the binary64 endpoints in the log.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit("Enable assertions")
log, folder = map(Path,sys.argv[1:])
(slo,shi,p), *rows = [list(map(int,row.split())) for row in (folder/'band').read_text().splitlines()]
epochs = [0,4,8,16,32,64]
assert 861 <= slo <= shi <= 1180
assert len(rows) in (65,97)
bands = [(1+Q(l,10**9),1+Q(h,10**9)) for l,h in rows]
assert all(a<=c<d<=b for (a,b),(c,d) in zip(bands,bands[1:]))
assert 0 < p <= 40_000_000
assert (Q('.96')/(1-Q(p,10**9))**2-Q('.92'))**25*bands[0][1]**16 < Q('.119')**25
assert bands[0][0]<=Q(slo,1000)<=Q(shi,1000)<=bands[0][1]

# z=K/K_R, sigma=S/K_R; z_0=s sigma. The corridor proof gives
# z>=min(1,z_0), z<=1.27 and (1-z')_+ <= .94 (1-z)_+.
m,d=Q(73,600),Q('.92')
assert Q('1.034')**16 < (m/Q('.11902'))**25 < (m/Q('.119'))**25 < Q('1.036')**16
assert Q(slo,1000)*Q('1.034')>Q('.89') and Q(shi,1000)*Q('1.036')<Q('1.25')
assert Q('.965')*Q('1.036')<1 and Q('1.229')*Q('1.034')>Q('1.27')
# Slack control on both clearing paths. Trial paths alone do not imply z>=.89.
L,H=Q('.861'),Q('1.229')
assert Q('.119')**25 > (Q('1.024')-d)**25 * H**16
assert Q('.11902')**25 < (Q('1.052')-d)**25 * L**16
assert Q('.97')**2*Q('1.024')>=Q('.96') and Q('.96')*Q('.97')*Q('1.052')<1
assert Q('1.2')**25*H**9<Q('1.5')**25
assert (Q('.96')*m*Q('.64')/2)**25 < Q('.046')**25*Q('.89')**41
assert (Q('.8')*(1-Q('.046')*Q('.11')*Q('.94')/Q('.06')))**25*L**9>Q('.69')**25
assert Q('.96')>Q('.979')**2
assert Q('.97')/Q('.03')*(1+Q('1.5')/(2*Q('.66')*Q('.979')))<71
assert Q('.69')-Q('.03')*Q('1.5') >= Q('.66')*Q('.97')
assert 71*Q('.014')<1
assert Q('.25')**37/Q('.75') < Q('1e-21')
assert Q('.48')**70/Q('.52') < Q('2e-21')
print('PASS corridor conversion, slack bound, series remainders')
axes={(e,a):[] for e in epochs for a in 'xy'}
done=[]
for line in log.read_text().splitlines():
    a,e,*rest=line.split()
    e=int(e)
    if a=='epoch':
        assert rest[0]=='k' and rest[2]=='dk'
        assert rest[-2]=='upper/1e10' and 0<int(rest[-1])<10**10
        done.append((e,int(rest[1]),int(rest[3])))
    else:
        j,lo,hi=rest
        axes[e,a].append((int(j),Q.from_float(float.fromhex(lo)),Q.from_float(float.fromhex(hi))))
assert [e for e,k,h in done]==epochs
assert all(k+(f-e)*h==l for (e,k,h),(f,l,_) in zip(done,done[1:]))
assert done[-1][2]==0 and all(0<k<14000 and h>=0 for _,k,h in done)
# Upper annual growth from the common consumption slope and intercept.
# At both endpoints check the affine majorant from concavity of the wage.
for y in (L,H):
    assert Q('.97')*d*y + Q('.11902')*(Q('.97')+1/Q('.5625'))*(Q('.64')+Q('.36')*y) - Q('.69')*Q('.119')/Q('.5625') < y+Q('.08')
nx,dy=(20,3) if slo<924 else ((12,4) if shi>1085 else (8,4))
for e in epochs:
    ymin,ymax=min(slo,965),1229
    if slo<924:
        ymin=max(ymin,((1-Q('.11')*Q('.94')**e)*1000/Q('1.036'))//1)
        if not e: ymax=min(ymax,shi+3*80)
    for a in 'xy':
        cells=axes[e,a]
        if a=='y':
            cells=cells[::-1]
        indices=list(range(nx)) if a=='x' else list(range(ymax,ymin,-dy))[::-1]
        assert [c[0] for c in cells]==indices
        left,right=bands[e] if a=='x' else (Q(ymin,1000),Q(ymax,1000))
        assert cells[0][1]<=left and cells[-1][2]>=right
        assert all(l<h for _,l,h in cells)
        assert all(l<L<=h<H for (_,l,h),(_,L,H) in zip(cells,cells[1:]))
    print('PASS epoch',e,nx,'x',len(indices),'closed rectangles')
