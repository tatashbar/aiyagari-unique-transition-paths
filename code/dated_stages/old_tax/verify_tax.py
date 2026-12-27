"""Verify integer household and Poisson comparisons at the three taxed prices."""
from pathlib import Path
from bisect import bisect_right
if not __debug__: raise RuntimeError("Enable assertions")
def verify(t):
    d=8*(100-t)+390
    u=160*d
    D=10**10*u
    rows=[tuple(u*int(v) for v in row.split()) for row in Path(__file__).with_name(f"t{t}.txt").read_text().splitlines()]
    assert all(len(row)==7 for row in rows)
    a,l,h,U,W,f,g=zip(*rows)
    assert a[0]==0 and a[-1]==120*D and all(x<y and x%1000==0 for x,y in zip(a,a[1:]))
    assert all(min(y)>0 for y in [l,h,U,W])
    for V in f,g:
        peak=0
        for x,y,z,w in zip(a,a[1:],V,V[1:]):
            assert z<=w and (w-z)*1000>=(peak-1)*(y-x)
            peak=max(peak,-(-(w-z)*1000//(y-x)))
    def interp(t,s):
        j=min(len(a)-2,bisect_right(a,s)-1)
        assert a[j]<=s<=a[j+1]
        return t[j]*(a[j+1]-s)+t[j+1]*(s-a[j]), a[j+1]-a[j]
    worst=0
    for i,p in enumerate([9,1]):
        income=(4+2*i)*D//5+t*351*10**10
        cash=[1039*(b//1000)+income for b in a]
        def poly(y,z,w):
            return 24*1039*y*(p*w+(10-p)*z)-25*1000*10*z*w
        sl=[]
        for b,m,c,v in zip(a,cash,[l,h][i],[f,g][i]):
            s=m-c
            sl.append(s)
            z,gap=interp(l,s)
            w,_=interp(h,s)
            assert poly(c*gap,z,w)<=0, (t,i,b/D)
            nextV=p*interp(f,s)[0]+(10-p)*interp(g,s)[0]
            worst=max(worst,b-v+(nextV+10*gap-1)//(10*gap))
        assert all(abs(v-u)<=D//10 for u,v in zip(sl,sl[1:]))
        c=[U,W][i]
        s=[m-v for m,v in zip(cash,c)]
        assert max(s)<=120*D
        for j,(x,y) in enumerate(zip(s,s[1:])):
            if max(x,y)<=0: continue
            assert x<y
            start=max(0,x)
            while start<y:
                stop=min(y,a[bisect_right(a,start)])
                def evaluate(z):
                    low,gap=interp(U,z)
                    high,_=interp(W,z)
                    return (c[j]*(y-z)+c[j+1]*(z-x))*gap,low*(y-x),high*(y-x)
                P,Q=evaluate(start),evaluate(stop)
                A=poly(*P);C=poly(*Q)
                B=poly(*(z+w for z,w in zip(P,Q)))-A-C
                assert min(A,C)>=0 and (B>=0 or B**2<=4*A*C),(t,i,j,a[j]/D)
                start=stop
    cost={10:2243,20:2197,36:2111}[t]
    assert worst+D//10000<cost*D//1000
    assert cost*16*d<1000*100*(100-t)*9
    print(f'PASS tax {t}%, price 1.039, {len(rows)} knots, supply < {cost}/1000 < demand')
if __name__=='__main__':
    for t in [10,20,36]: verify(t)
