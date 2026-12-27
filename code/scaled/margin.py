"""Final exact scalar inequalities. No previously calculated numerical output is read."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from itertools import chain
import csv
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent
beta=F('.96')
d=F('.75')
h0=F('.95999')
tau=F('.984')
rho=beta/h0
t0=F('.032')
factor=F('1.0023')
De=F('1.82')
Dl=F('26.05')
r=F('.01')
G=(F('.152'),F('.169'))
assert d**14*t0<=F('.0006')
assert F('.81')**14*F('.034')<=F('.0018')
assert F('.87')*F('.034')**2+r<=F('.105')**2
assert rho*F('.998871')**2<1
assert F('.999995')**2*rho>=1
def dec(x,up=False):
    n=(x*10**12).__ceil__() if up else (x*10**12).__floor__()
    return ('-' if n<0 else '')+str(abs(n)//10**12)+'.'+str(abs(n)%10**12).zfill(12)
@lru_cache(None)
def sec(v):
    if not v:return F('.64'),F('.64')
    L,H=10**15,3*10**15
    while H-L>1:
        m=(L+H)//2
        if F(m,2*10**15)**25*(1+v)**16<=1:L=m
        else:H=m
    lo,hi=F(L,2*10**15),F(H,2*10**15)
    assert lo**25*(1+v)**16<=1<hi**25*(1+v)**16
    return sorted([(1-lo)/v,(1-hi)/v])
def grid():
    groups=[]
    for tag in 'el':
        rows=[]
        for file in sorted(root.glob(tag+'[0-9]*.txt')):
            data=[list(map(F,line.split())) for line in file.read_text().splitlines()]
            a,b=data[0][0],data[-1][1]
            assert a*b>=0
            lower,upper=1,0
            for v,w,h,H,t,T in data:
                assert v<w and h==H>=h0 and t==T==tau
                rows.append((v,w))
                z=min(v*v,w*w)
                if tag=='e':
                    assert F('.96219')<=h<=h0*factor*(1+De*z)
                else:
                    assert h<=h0*(1+Dl*z)
                    assert h<=h0*F('1.003') or h<=h0*(1+Dl*z/2)
                lower=min(lower,h*F('.5625')*tau*sec(w)[0])
                upper=max(upper,h*F('.5625')*tau*sec(v)[1])
            groups.append((file,tag=='e',a,b,lower,upper))
        end=F('-.1')
        for v,w in sorted(rows):
            assert v==end
            end=w
        assert end==F('.1')
    return groups
def credit():
    x=Dl*r
    late=G[1]*F('.997')*(1-x/2+x*x/6-x**3/24)
    early=G[0]/(1+De*r)
    return min(early,late)*r/factor**14
def bound(rows,sign,limit,verbose=False):
    d=F(".81") if sign<0 else F(".75")
    init=max(f[-1] for _,early,a,b,_,_,f in rows if early and (b>0)==(sign>0) and min(abs(a),abs(b))<=limit)
    cost=init
    m=beta/F('.96219')*d*d
    for t in range(1,16):
        stage=[]
        for path,early,a,b,lo,hi,(f0,f1l,f1h,f2,_) in rows:
            if early!=(t<=14):continue
            assert f1l<=f1h
            gap=lo-f0-G[0 if early else 1]
            assert gap>0,(path,gap)
            j=hi+f1h if (b>0)==(sign>0) else -lo-f1l
            q=max(j/(2*gap),min(abs(a),abs(b))/(limit*d**t))
            stage.append((f2+q*(j-q*gap),path.name))
        penalty,name=max(stage)
        penalty=max(0,penalty)
        cost+=penalty*(m**t if t<=14 else m**14*rho*d*d/(1-rho*d*d))
        if verbose:print(t,name,dec(penalty,True))
    return init,cost
def verify(inputs,dest):
    groups=grid()
    results=[]
    for key,table in inputs.items():
        assert len(table)==2*len(groups)
        rows=[(*g,item) for g,item in zip(groups+groups,table)]
        with (dest/('charges_'+key+'.csv')).open('w',newline='') as stream:
            out=csv.writer(stream)
            out.writerow(['side','file','v_low','v_high','clearing_min','clearing_max','f0','f1_min','f1_max','f2','initial'])
            for j,(file,early,a,b,low,high,fees) in enumerate(rows):
                out.writerow(["minus" if j<len(groups) else "plus",file.name,dec(a),dec(b),dec(low),dec(high,True),*map(dec,fees)])
        for sign,size in [(-1,F('.03321')),(1,F('.02929'))]:
            init,cost=bound(rows[:len(groups)] if sign<0 else rows[len(groups):],sign,size)
            gap=credit()-size**2*cost
            print(key,sign,'initial',dec(init,True),'total',dec(cost,True),'credit',dec(credit()),'gap',dec(gap))
            assert gap>0
            results.append((sign,size,cost))
    with (dest/'rate_margins.csv').open('w',newline='') as stream:
        out=csv.writer(stream)
        out.writerow(['scale','rho_min','rho_max','credit_lower','cost_upper','margin_lower'])
        for v in map(F,['-.03321','-.03','-.0154','0','.0158','.025','.02929']):
            cost=max(c for sign,size,c in results if sign*v>=0 and abs(v)<=size)*v*v
            out.writerow([dec(1+v),1,str(rho),dec(credit()),dec(cost,True),dec(credit()-cost)])
    print('PASS both boundary estimates for every rho from 1 through',rho)
