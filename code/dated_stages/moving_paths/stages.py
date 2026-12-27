"""Exact comparison tests for the dated portions."""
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
        return c[j]+Q('.04')*Rn*(s-a[j])
    return c[j]+(s-a[j])*(c[j+1]-c[j])/(a[j+1]-a[j])
beta=Q('.96')

R0=Q('1.04182')
Rn=R0
def test(stage,low,high,ncells,curb):
    cells=rows(f'fee{stage}.txt',10**6)
    assert len(cells)==ncells and all(len(r)==48 and max(map(abs,r))<10 for r in cells)
    axis=sorted({y for r in cells for y in r[:4]})
    assert axis[0]==low and axis[-1]==high
    for x,X in zip(axis,axis[1:]):
        for z,Z in zip(axis,axis[1:]):
            assert any(a<=x<X<=b and c<=z<Z<=d for a,b,c,d,*_ in cells)
    worst=0
    for x,X,z,Z,t,k,*w in cells:
        assert x<X and z<Z and 1<=t<=Q('1.048') and k>0
        total=Q('4.671')*X*k
        for j,p in enumerate([Q('.9'),Q('.1')]):
            offset=21*j
            total+=max(p*w[i+1]+(1-p)*w[i+2] for i in range(offset,offset+21,3))/2
        worst=max(worst,total)
    assert worst<curb
    print('PASS stage',stage,'cells',ncells,'max charge',worst)

# Additional upper consumption comparisons following productivity cuts.
assert len((here.parent/'capital_bounds'/'forced122000.txt').read_text().splitlines()[-1].split())==20
assert max(len(v.split()) for v in (here.parent/'capital_bounds'/'forced117000.txt').read_text().splitlines())==56
for stage,Z,high,r,w,ncells in [(61,'1.22','1.202','1.0269','1.069',96),(62,'1.17','1.153','1.0299','1.053',60)]:
    high,r,w=map(Q,[high,r,w])
    assert Q(Z)<high*Q('1.0153')
    assert (r-Q('.92'))**25*high**16<Q('.12044')**25 and high**9<w**25
    assert Q('.04')*(w*Q('1.2')+w/(r-1)+Q('.16')*w/(r-Q('.8')))<2
    test(stage,Q('.983'),high,ncells,Q('.996'))
    b,o,d,l,h=zip(*rows(f'high{stage}.txt',10**10))
    assert (b,o,d)==(a,rules[0],rules[1])
    assert all(c[0]>0 and all(i<=j for i,j in zip(c,c[1:])) for c in (l,h))
    for i,c in enumerate((l,h)):
        p=Q(9-8*i,10)
        end=w*Q(4+2*i,5)
        def poly(y,u,v):
            return beta*r*y*(p*v+(1-p)*u)-u*v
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
                assert min(A,C)>=0 and (B>=0 or B*B<=4*A*C), (stage,i,float(x),float(y),float(A),float(C),float(B))
                start=stop

    print('PASS upper household comparison',stage)
# Dated subsolutions, exact rational interpolation.
l,h=rules[:2]
for t in range(54,0,-1):
    stage,low,R,w,count=((1,'.86','1.053','.947',24) if t<8 else
                         (8,'.927','1.0465','.973',9) if t<17 else
                         (17,'.962','1.04352','.98615',27))
    low,R,w=map(Q,[low,R,w])
    if t==stage:
        assert 1-Q('.13')*Q('.9')**t>=Q('1.016')*low
        assert (R-Q('.92'))**25*low**16>Q('.12049')**25 and low**9>w**25
        test(stage,low,Q('1.133'),count,Q('.981'))
    b,L,H,o,d=zip(*rows(f'low{t}.txt',10**10))
    assert (b,o,d)==(a,rules[2],rules[3])
    for i,(c,nxt) in enumerate(((L,l),(H,h))):
        assert all(0<x<=y for x,y in zip(c,c[1:]))
        p=Q(9-8*i,10)
        end=w*Q(4+2*i,5)
        for x,u,v in zip(a,c,nxt):
            assert u<=v
            y=x*R+end-u
            assert y>=0 and beta*Rn*u*(p/interp(y,l)+(1-p)/interp(y,h))<=1
    Rn,l,h=R,L,H
print('PASS 54 dated lower tables')
