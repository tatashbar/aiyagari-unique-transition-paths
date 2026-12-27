"""Independent log TFP corridor by integer enclosure and exact mass propagation.
Usage: python3 capital_bounds_check.py [witness-directory]
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from bisect import bisect_right
import sys
if not __debug__: raise SystemExit('Assertions required')
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'capital_bounds'
beta,alpha,d=map(Q,('.96','.36','.92'))
m=1/beta-d
B=alpha/((1-alpha)*m)
scale=2500*2**40
unit=scale//2500
end=9000
assets=range(0,(end+1)*unit,unit)
labels=(0,1)
ceiling=Q('1.42')
def down(x): return int(x*scale)
def up(x): return -((-x*scale)//1)
@lru_cache(None)
def price(x):
    target=(x**9*scale**25)//1
    a,b=scale//2,2*scale
    while b-a>1:
        p=(a+b)//2
        if p**25<=target: a=p
        else: b=p
    assert a**25<=target<b**25
    return (a,b,down(d+m*Q(a,scale)/x),up(d+m*Q(b,scale)/x))
def wage(x): return Q(price(x)[0],scale)
def gross(x,high=False): return Q(price(x)[2+high],scale)
def step(x): return 1+Q('.87')*(x-1)
def initial_checks():
    r0,r1=Q('1.04044'),Q('1.04049')
    zmin=m/(r1-d)
    zmax=m/(r0-d)
    assert zmin**25>Q('1.0153')**16
    assert Q('.13')*Q('.90')**55<Q('.0004')
    assert Q('1.15')/Q('1.0153')<Q('1.133')
    assert Q('1.22')/Q('1.0153')<Q('1.202')
    assert Q('1.17')/Q('1.0153')<Q('1.153')
    assert Q('.9996')/Q('1.016')>Q('.983')
    assert (zmin/Q('1.01'))**25>Q('.9996')**16
    assert (zmax/Q('.99'))**25<Q('1.033')**16
    assert (zmax/Q('.90'))**25<Q('1.20')**16
    assert (zmin/Q('1.10'))**25>Q('.87')**16
    assert Q('.87')**9>Q('.95')**25 and Q('.87')**16*Q('1.1')**25>1
    assert zmin**9/Q('1.01')**25>Q('.9899')**16
    assert zmax**9/Q('.99')**25<Q('1.023')**16
    assert wage(Q('1.17'))>Q('1.023') and gross(Q('1.17'),True)<r0
    assert wage(Q('.9996'))>Q('.9899') and gross(Q('.9996'))>r0
    assert B*Q('.9996')*Q('.8')>Q('3.6')
    assert d+m/alpha<ceiling
    print('initial stock and prehistory comparisons passed',flush=True)

def floor_path(x,n):
    values=[x]
    for _ in range(n):
        z=Q(down(step(values[-1])),scale)
        assert 1<=z<=values[-1] and z<=step(values[-1])
        values.append(z)
    return values

def preliminary():
    h=Q('.87')
    assert d>h and (1+beta)*gross(step(ceiling))-h>1 and gross(ceiling)>1
    for j in range(420):
        a=1+Q(j,1000)
        z=a+Q(1,1000)
        t=step(a)
        difference=d*z+m/alpha*Q(price(z)[1],scale)-step(z)
        slope=beta*gross(step(z))*(gross(z)-h)-h*(gross(t,True)-h)
        slope-=beta*(1-alpha)*m*h*Q(price(t)[1],scale)*difference/(t*t)
        assert slope>Q('.001')
    for j in range(210):
        a=1+Q(j,500)
        z=a+Q(1,500)
        path=floor_path(a,90)
        low=high=4*scale//5
        for date in reversed(range(90)):
            w=price(path[date])[0]
            R=price(path[date+1])[3]
            def improve(i,A,C):
                income=w*(4+i*2)//5
                return min(income,income//25+10*A*C*scale//(R*(9*C+A)))
            low,high=improve(0,low,high),improve(1,high,low)
        gain=d*z+m/alpha*Q(price(z)[1],scale)
        assert gain-(1-beta)*gross(z)*z-Q(low+high,2*scale)/B<ceiling
    print('positive tangent and 1.42 envelope passed',flush=True)

def cash(x,i,high=False):
    priceband=price(x)
    return (priceband[high]*(4+i*2)+4*high)//5,priceband[2+high]

def thresholds(c,x,upper=False):
    # Harmonic-mean Euler thresholds on the saving grid.
    multiplier=250*scale
    denominator=24*price(x)[2 if upper else 3]
    out=[]
    for i in labels:
        y=[]
        for k,l,r in zip(assets,c[i],c[1-i]):
            den=denominator*(l+9*r)
            y.append(k+(l*r*multiplier+upper*(den-1))//den)
        if not upper: assert y[0]>0 and all(a<b for a,b in zip(y,y[1:]))
        out.append(y)
    return out

def interpolate(a,b,l,r,x): return a*(r-x)+b*(x-l)
def lower_curve(row,i,money):
    if i==0: return money
    if i>end: return row[-1]-assets[-1]+(money-row[-1])//25
    # Chord of the policy in cash units.
    x0,x1=row[i-1:i+1]
    return interpolate(row[i-1]-assets[i-1],row[i]-assets[i],x0,x1,money)//(x1-x0)

def prior(x,threshold):
    curve=[]
    for i,row in enumerate(threshold):
        y,r=cash(x,i)
        c=[]
        j=0
        for a in assets:
            m=y+r*a//scale
            while j<=end and row[j]<m: j+=1
            c.append(lower_curve(row,j,m))
        assert c[0]>0
        curve.append(c)
    return curve

def continuation(start):
    seq=floor_path(start,140)
    floor=[[4*scale//5+a//25 for a in assets]]*2
    for t in reversed(range(140)):
        floor=prior(seq[t],thresholds(floor,seq[t+1]))
    return floor

def rows(name,level,conv):
    path=root/f'{name}{int(level*100000)}.txt'
    return [[conv(s) for s in line.split()] for line in path.read_text().splitlines()]

def cap_policy(level):
    proposals=rows('cap',level,int)
    assert len(proposals)==len(assets)
    assert all(len(y)==2 and 0<=min(y)<=max(y)<=end for y in proposals)
    c=[]
    for i in labels:
        y,r=cash(level,i,True)
        curve=[y+(r*a+scale-1)//scale-assets[t[i]] for a,t in zip(assets,proposals)]
        assert min(curve)>0
        c.append(curve)
    upper=thresholds(c,level,True)
    for i in labels:
        y,r=cash(level,i)
        for a,t in zip(assets,proposals):
            if t[i]:
                assert upper[i][t[i]]<=y+r*a//scale
        for j in range(1,end+1):
            upper[i][j]=max(upper[i][j],upper[i][j-1])
    return upper

def advance(law,x,threshold):
    # Keep exact conditional mass numerators for each draw. No probability rounding.
    nxt=[{},{}]
    for i in labels:
        y,r=cash(x,i)
        for j,n in law[i].items():
            a=y+r*assets[j]//scale
            k=max(0,bisect_right(threshold[i],a)-1)
            for z in labels:
                nxt[z][k]=nxt[z].get(k,0)+n*(9 if i==z else 1)
    return nxt

def check_predecessor(row,x,next_stock,law):
    # Integrate the savings upper bound directly, then add the beta R margin.
    total=sum(law[0].values())
    assert total>0 and total==sum(law[1].values())
    save=wealth=0
    for i in labels:
        y,r=cash(x,i)
        Y,R=cash(x,i,True)
        for j,n in law[i].items():
            a=assets[j]
            floor=y+r*a//scale
            upper=Y+(R*a+scale-1)//scale
            c=lower_curve(row[i],bisect_right(row[i],floor),floor)
            save+=n*(upper-c)
            wealth+=n*a
    mean=Q(wealth,2*total*scale)
    assert mean<=B*x
    bound=Q(save,2*total*scale)+beta*gross(x,True)*(B*x-mean)
    assert bound<B*next_stock,(x,next_stock,bound-B*next_stock)
    return B*next_stock-bound

def reduce_cap(level,target):
    witness=rows('forced',level,Q)
    start=continuation(target)
    initial=[{0:1},{0:1}]
    bounds=[None]*61
    assert level==ceiling and len(witness)==1
    future=start
    after=target
    margin=1
    for x in witness[0]:
        assert Q("1.20")<x<=level
        row=thresholds(future,after)
        margin=min(margin,check_predecessor(row,x,after,initial))
        future=prior(x,row)
        after=x
    assert after==level
    print("zero lower wealth tests",len(witness[0]),"minimum gap floor in 1e-14 units",int(margin*10**14),flush=True)

initial=[{0:1},{0:1}]
def cdf(law):
    # Lower .86 times the old support to the previous grid point.
    y=[0]*(end+1)
    for a,n in law.items():
        y[86*a//100]+=n
    assert sum(y)==10**60
    for j in range(1,len(y)): y[j]+=y[j-1]
    return y
def dominance(C,law):
    for i,t in enumerate(law):
        n=sum(t.values())
        assert C[i][-1]%n==0
        den=C[i][-1]//n
        acc=0
        for j in sorted(t):
            if j: assert acc*den>=C[i][j-1],(i,j)
            acc+=t[j]
        assert acc*den==C[i][-1]
def old():
    lower,upper=Q('1.015'),Q('1.016')
    assert (m/Q('.12049'))**25>lower**16
    assert (m/Q('.12044'))**25<upper**16
    assert (m/(Q('.12044')*Q('.95')))**25<Q('1.101')**16
    assert Q('.86')**16*Q('1.10')**25<1
    law=initial
    policy=cap_policy(upper)
    for _ in range(60): law=advance(law,lower,policy)
    print('old stationary lower law built',flush=True)
    return [cdf(r) for r in law]
def reduce(C,level,target):
    witness=rows('forced',level,Q)
    future0=continuation(target)
    bounds=[None]*61
    cap=cap_policy(level)
    margin=1
    count=0
    for stage,tests in enumerate(witness,1):
        laws=[initial]*61
        for j in range(60,1,-1):
            if bounds[j] is not None: laws[j-1]=advance(laws[j],bounds[j],cap)
        for law in laws[1:]: dominance(C,law)
        future=future0
        after=target
        assert 0<len(tests)<=60
        for i,x in enumerate(tests,1):
            assert Q('1.033')<x<=level
            row=thresholds(future,after)
            margin=min(margin,check_predecessor(row,x,after,laws[i]))
            count+=1
            bounds[i]=max(x,bounds[i] or Q(0))
            after=bounds[i]
            future=prior(after,row)
    if level==Q('1.22'): assert len(witness[-1])==20
    if level==Q('1.17'): assert max(map(len,witness))==56
    assert min(witness[-1])>Q('1.101') and witness[-1][-1]==level
    print('cap',level,'to',target,'stages',stage,'tests',count,'CDF comparisons',120*stage,
          'minimum gap floor in 1e-14 units',int(margin*10**14),flush=True)
if __name__=='__main__':
    initial_checks()
    preliminary()
    reduce_cap(ceiling,Q('1.22'))
    C=old()
    for a,b in ((122,117),(117,115)): reduce(C,Q(a,100),Q(b,100))
