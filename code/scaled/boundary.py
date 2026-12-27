"""Independent scalar check. Run python3 code/scaled/boundary.py outputs/scaled/charges_B.csv."""
import csv, sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit('FAIL assertions disabled')
charges = Path(sys.argv[1] if len(sys.argv)>1 else 'outputs/scaled/charges_B.csv')
base = Path(__file__).resolve().parent
beta, h0, he = map(Q, ['.96','.95999','.96219'])
rho = beta/h0
early, late, factor = map(Q,['.152','.169','1.0023'])
x = Q('.2605')
credit = min(early/Q('1.0182'), late*Q('.997')*(24-x*(12-x*(4-x)))/24)/(100*factor**14)
assert rho*Q('.998871')**2 < 1 <= rho*Q('.999995')**2
assert Q('.87')*Q('.034')**2 + Q('.01') <= Q('.105')**2

def check_grid(file, a, b, lo, hi):
    # Compare the printed clearing bounds to the endpoint secants by taking powers.
    start=a
    for line in (base/file).read_text().splitlines():
        l,u,h,k,t,w=map(Q,line.split())
        assert l==start and l<u and h==k>=h0 and t==w==Q('.984')
        start=u
        z=min(l*l,u*u)
        if file[0]=='e':
            assert he<=h<=h0*factor*(1+Q('1.82')*z)
        else:
            y=Q('26.05')*z
            assert h/h0-1<=min(y,max(Q('.003'),y/2))
        for v,target,sgn in [(u,lo,1),(l,hi,-1)]:
            m=target/(Q(9,16)*h*t)
            if v==0:
                assert sgn*(Q(16,25)-m)>=0
            else:
                assert sgn*v*((1-m*v)**25*(1+v)**16-1)>=0
    assert start==b

def verify(side, size, decay, cap, tail):
    assert size<=cap and cap*decay**14<=tail
    stages={'e':[], 'l':[]}
    initial=0
    with charges.open() as f:
        rows=csv.reader(f)
        next(rows)
        for tag,file,*fields in rows:
            if side!=tag: continue
            a,b,lo,hi,f0,fl,fu,f2,start=map(Q,fields)
            assert a<b and a*b>=0 and lo<=hi and fl<=fu
            check_grid(file,a,b,lo,hi)
            aligned=(side=='minus')==(b<=0)
            floor=min(abs(a),abs(b))
            if file[0]=='e' and aligned and floor<=size:
                assert start>0
                initial=max(initial,start)
            slope=hi+fu if aligned else -(lo+fl)
            gap=lo-f0-(early if file[0]=='e' else late)
            assert gap>0
            stages[file[0]].append((a,b,floor,slope,gap,f2))
    for stage in stages.values():
        left=Q('-.1')
        for a,b,*rest in sorted(stage):
            assert left==a
            left=b
        assert left==Q('.1')
    total=initial*size**2
    for n in range(1,16):
        # Maximize directly in |v| on the half-line starting at the nearest endpoint.
        theta=size*decay**n
        loss=0
        for _,_,minimum,j,g,f2 in stages['e' if n<=14 else 'l']:
            m=theta*j
            extra=m*m/(4*g) if m>=2*g*minimum else minimum*(m-g*minimum)
            loss=max(loss,theta**2*f2+extra)
        weight=(beta/he)**min(n,14)
        if n==15:
            # Each subsequent maximum decreases by at least the factor decay^2.
            weight*=rho/(1-rho*decay**2)
        total+=weight*loss
    assert 0<total<credit
    print('PASS B',side,'credit >=',int(credit*10**12),'cost <=',-(-total*10**12//1),
          'gap >=',int((credit-total)*10**12),'in units of 1e-12')
    return total/size**2

neg=verify('minus',*map(Q,['.03321','.81','.034','.0018']))
pos=verify('plus',*map(Q,['.02929','.75','.032','.0006']))
print('PASS B coefficient upper bounds, 1e-9 units:',-(-neg*10**9//1),-(-pos*10**9//1))
assert neg<=Q('1.302167') and pos<=Q('1.673271')
assert credit>=Q('.001436335587')
with charges.with_name('rate_margins.csv').open() as f:
    records=csv.reader(f)
    next(records)
    seen=set()
    for row in records:
        s,r1,r2,budget,spend,gap=map(Q,row)
        seen.add(s)
        assert Q('.96679')<=s<=Q('1.02929') and r1==1 and r2==rho
        cost=(neg if s<1 else pos)*(s-1)**2
        assert credit>=budget and cost<=spend and 0<gap<=credit-cost
    assert min(seen)<1<max(seen)
print('PASS B independently confirms the rate table')
