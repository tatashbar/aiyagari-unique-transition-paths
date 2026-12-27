"""Exact whole-domain checks for both piecewise linear household enclosures.
All operations after decimal parsing are integer operations.
"""
from pathlib import Path
from bisect import bisect_right
from math import gcd

S = 10**14

def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)

def read(s):
    t,f=s.split('.')
    check(len(f)==14 and t.isdigit() and f.isdigit())
    return int(t+f)

def verify(r):
    f=Path(__file__).with_name('R%d.txt'%r)
    rows=[list(map(read,line.split())) for line in f.read_text().splitlines()]
    check(all(len(row)==5 for row in rows))
    a,L0,L1,U0,U1=zip(*rows)
    check(a[0]==0 and a[-1]==400*S and all(x%100000==0 for x in a))
    check(all(x<y for x,y in zip(a,a[1:])))
    for low,high in [(L0,U0),(L1,U1)]:
        check(all(0<l<=u and u-l<=S//100000 for l,u in zip(low,high)))
    pieces=0
    for side,low,high in [(-1,L0,L1),(1,U0,U1)]:
        for p,y,c in [(9,8,low),(1,12,high)]:
            v=[x//100000*r+y*(S//10)-z for x,z in zip(a,c)]
            check(0<=v[0] and v[-1]<=a[-1])
            b=24*r*side
            h=25*100000*10*side
            def quadratic(x,z,t):
                return b*x*(p*t+(10-p)*z)-h*z*t
            for k in range(len(a)-1):
                v0,v1=v[k],v[k+1]
                check(0<=1000*(v1-v0)<=999*(a[k+1]-a[k]),'slope',k)
                if side==1 and v1==0:
                    continue
                j=bisect_right(a,v0)-1
                while True:
                    w0=max(v0,a[j])
                    w1=min(v1,a[j+1])
                    D=v1-v0 or 1
                    W=a[j+1]-a[j]
                    def vertex(w,i):
                        X=(c[k]*(v1-w)+c[k+1]*(w-v0)) if v0!=v1 else c[k+i]
                        Z=low[j]*(a[j+1]-w)+low[j+1]*(w-a[j])
                        T=high[j]*(a[j+1]-w)+high[j+1]*(w-a[j])
                        return X*W,Z*D,T*D
                    x,z,t=vertex(w0,0)
                    X,Z,T=vertex(w1,1)
                    A=quadratic(x,z,t)
                    C=quadratic(X,Z,T)
                    B=quadratic(x+X,z+Z,t+T)-A-C
                    # A(1-u)^2 + B u(1-u) + C u^2 >= 0 for 0<=u<=1
                    check(A>=0 and C>=0 and (B>=0 or B*B<=4*A*C),
                          'quadratic',side,p,k,j,a[k],v0,v1,A,B,C)
                    pieces+=1
                    if w1==v1: break
                    j+=1
    print('PASS',r,'/100000,',len(rows),'nodes,',pieces,'quadratic pieces')
if __name__=='__main__':
    for r in (104044,104049):
        verify(r)
