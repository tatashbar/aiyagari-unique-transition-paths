"""Verify both endpoint consumption tables by exact affine composition.

Run python3 stationary.py DIRECTORY containing R104044.txt and R104049.txt.
Use the integer parameter t = current asset displacement / panel length.
On each piece of a panel compare the signs of a quadratic in t and check
its vertex only when interior. No calls to the original table checker.
"""
import sys
from pathlib import Path

if not __debug__: raise RuntimeError("enable assertions")
P = 10**14

def parse(s):
    x,y = s.split('.')
    assert len(y) == 14 and x.isdecimal() and y.isdecimal()
    return int(x)*P+int(y)

def panel(root, R):
    table = [tuple(map(parse,line.split())) for line in (root/f'R{R}.txt').read_text().splitlines()]
    assert all(len(row)==5 for row in table)
    a,lo0,lo1,hi0,hi1=zip(*table)
    assert a[0]==0 and a[-1]==400*P and 140*P in a
    assert all(x<y for x,y in zip(a,a[1:]))
    assert all(0<u<=v<=u+P//100000 for lower,upper in [(lo0,hi0),(lo1,hi1)] for u,v in zip(lower,upper))
    # Recompute the policy in units of 1/(100000*P), avoiding any
    # lattice assumption on the original asset knots.
    knots=[x*100000 for x in a]
    limit=a.index(140*P)
    count=0
    for upper,pol in [(False,(lo0,lo1)),(True,(hi0,hi1))]:
        for state,c in enumerate(pol):
            next_a=[R*x+100000*((4+2*state)*P//5-y) for x,y in zip(a,c)]
            assert 0<=next_a[0] and next_a[limit]<=knots[limit] and next_a[-1]<knots[-1]
            k=0
            for j,(left,right) in enumerate(zip(next_a,next_a[1:])):
                length=right-left
                assert 0<=1000*length<=999*(knots[j+1]-knots[j])
                if upper and right==0:continue
                start=0
                while True:
                    while knots[k+1]<=left+start:k+=1
                    end=1 if length==0 else min(knots[k+1],right)-left
                    unit=length or 1
                    assert 0<=start<end<=unit
                    # Successor consumption polynomials in t, with
                    # common denominator width*P.
                    width=knots[k+1]-knots[k]
                    def successor(values):
                        diff=values[k+1]-values[k]
                        return values[k]*width+diff*(left-knots[k]),diff*length
                    s,ds=successor(c)
                    h,dh=successor(pol[1-state])
                    z,dz=width*c[j],width*(c[j+1]-c[j])
                    # Numerator of c - H_i(successors)/(.96 R) up
                    # to strictly positive factors. Require >=0 for
                    # upper, <=0 for lower.
                    sign=1 if upper else -1
                    b=sign*24*R
                    w=sign*25000000
                    L=b*(s+9*h);dL=b*(ds+9*dh)
                    C=z*L-w*s*h
                    B=z*dL+dz*L-w*(s*dh+ds*h)
                    A=dz*dL-w*ds*dh
                    def evaluate(offset):
                        return (A*offset+B*unit)*offset+C*unit**2
                    assert evaluate(start)>=0 and evaluate(end)>=0
                    if 2*A*start < -B*unit < 2*A*end:
                        assert 4*A*C>=B**2
                    count+=1
                    if end==unit:break
                    start=end
    print(f'PASS independent stationary consumption at {R}/100000 on {count} quadratic pieces')

if __name__=='__main__':
    for rate in (104044,104049):panel(Path(sys.argv[1]),rate)
