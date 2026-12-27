from fractions import Fraction as F
from functools import lru_cache
from subprocess import run
from math import floor,ceil
P=10**8
Z=F('1.301')
a=F('.984'); A=F('.986')
incr=F('.018')
@lru_cache(None)
def wage(x):
    n=x.numerator**9*P**25
    d=x.denominator**9
    l,h=P//2,2*P
    while h>l+1:
        m=(l+h)//2
        if m**25*d<=n:l=m
        else:h=m
    assert d*l**25<=n<d*h**25
    return l,h
def r(x,i):
    return 92*P//100+(floor,ceil)[i]((F('.12044'),F('.12049'))[i]*wage(x)[i]/x)
def down(x):return F(floor(P*x),P)
def up(x):return F(ceil(P*x),P)
def T(x):return down(a+min(F('.90')*(x-a),F('.87')*(x-a)))
def G(x):return min(Z,up(F('.92')*x+F('.08')*A+(incr if x<a else F('.019'))*A))
def upper_p(x):
    # Invert T and compose G for each possible age.
    u=x;best=x
    for j in range(80):
        u=min(Z,up(a+(u-a)/F('.9' if u<a else '.87')))
        if u<F('.838'):return best
        v=u
        for k in range(j+1):v=G(v)
        best=max(best,v)
        if u==Z:return best
    v=Z
    for _ in range(80):v=G(v)
    return max(best,v)
def generate(lo,hi,cmd):
    z=['181',f'{r(hi,0)} {wage(lo)[0]} {r(lo,1)} {wage(hi)[1]}']
    for _ in range(180):
        lo=T(lo);hi=G(hi)
        z.append(f'{r(lo,1)} {wage(lo)[0]} {r(hi,0)} {wage(hi)[1]}')
    data=run([cmd],input='\n'.join(z)+'\n',text=True,capture_output=True,check=True).stdout
    return {F(k,P):[a,b,c,d] for k,a,b,c,d in (map(int,t.split()) for t in data.splitlines())}
def bins():
    return list(range(0,100,5))+list(range(100,500,10))+list(range(500,1000,25))+list(range(1000,2000,50))+list(range(2000,4000,100))+[4000,5000,6000,-1]
def dec(n,p):
    return f'{n//10**p}.{n%10**p:0{p}d}'
def write(dest,txt,cmd):
    assert T(F('.838'))>=F('.848') and G(Z)<=Z
    assert F('.838')*F('1.015')>=F('.85')
    assert a*F('1.016')<1<A*F('1.015')
    assert F('1.32')<Z*F('1.015')
    assert F('.5625')<F('4.68')*F('.12044')
    assert F('.64')**25>F('.40')**25*Z**41
    assert r(Z,0)>=102*P//100 and r(F('.838'),1)<=1056*P//1000
    assert wage(F('.838'))[0]*4>=5*P*3//4 and wage(Z)[1]*10<=11*P
    assert F('.04')*F('1.32')*51<3
    assert F('.04')*F('.75')+F('.5')/F('1.056')>F('.5')
    last=848
    n=0
    dest.write('0.9 0.0463 0.015 0.00021\n')
    for line in txt:
        i,I,j,J,tau,slope,c0,c1=map(int,line.split())
        if j==838:
            if n: assert F(end,1000)>=upper_p(F(last,1000))
            assert i==last<I<=1301
            last=I
            left=i
            end=838
            tab=generate(F(i,1000),F(I,1000),cmd)
            bounds=[]
            for state in range(2):
                for b,B in zip(bins(),bins()[1:]):
                    l=tab[F(b,100)][2*state]
                    h=tab[F(B,100) if B>=0 else F(-1,P)][2*state+1]
                    assert 0<l<=h
                    bounds.append((state,' '.join([dec(b,2),dec(B,2) if B>=0 else '-1',dec(l,8),dec(h,8)])))
        assert (i,I,j)==(left,last,end) and j<J<=1301
        end=J
        assert min(tau,slope,c0,c1)>0
        assert F(c0+c1,2)+F(468*I*slope,100000)<998000
        prices=' '.join(dec(x,3) for x in [i,I,j,J])
        for state,bound in bounds:
            dest.write(f'{state} {prices} {bound} {dec(tau,3)} {dec(slope,6)} {dec([c0,c1][state],6)}\n')
            n+=1
    assert F(last,1000)>=G(F('1.297')) and F(end,1000)>=upper_p(F(last,1000))
    return n
