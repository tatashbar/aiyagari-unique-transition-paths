#!/usr/bin/env python3
"""Interval proof for stationary clearing with four deterministic stages.
Python 3.9+, standard library only. Every interval endpoint is an integer
multiple of 10^(-24). No floating point or library transcendental functions.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import isqrt
# Adapted from T. Atashbar (2026), Paper 2 v1.2, code/certificates/unique.py.
# MIT License. New inputs and extra reset checks.
beta,carry,g=map(F,['.42','.028137','.147'])
star=g*g/beta
a=[0,F('.01'),F('.004'),F('.995')*beta*g,0]
income=[g**i + a[i+1]-star*a[i] for i in range(4)]
target0=(star-carry)*sum(a)
assert all(t>0 for t in income)
assert F('.08')*beta>F('.183')**2
assert (F('.08')-carry)*(F('.183')*income[0]-income[1])/(F('.08')+F('.183'))>target0
assert star==F('.05145')
assert g**4<F('.75') and g*F('.75')<1


S=10**24

class I:
    __slots__=('l','u')
    def __init__(self,l,u):
        assert l<=u
        self.l,self.u=l,u
    def __add__(a,b):
        return I(a.l+b.l,a.u+b.u)
    def __sub__(a,b):
        return I(a.l-b.u,a.u-b.l)
    def __mul__(a,b):
        if a.l>=0 and b.l>=0:
            return I(a.l*b.l//S,-((-a.u*b.u)//S))
        v=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u)
        return I(min(v)//S,-((-max(v))//S))
    def __truediv__(a,b):
        assert b.l>0
        return I(a.l*S//(b.u if a.l>=0 else b.l),-((-a.u*S)//(b.l if a.u>=0 else b.u)))
    def __repr__(a):
        return '[%d,%d]/10^24'%(a.l,a.u)
def q(n,d=1): return I(n*S//d,-((-n*S)//d))
def band(l,u): return I(q(l).l,q(u).u)
Z,O,T=q(0),q(1),q(2)
Y=list(map(q,income))
D,target=q(carry),q(target0)
B=q(1,2)
R0=q(star)
def growth_at(r):
    # Floor and ceiling of S sqrt(beta*r/S) on the integer lattice.
    h=isqrt(r*S*beta.numerator//beta.denominator)
    return I(h,h+1)
class J:
    """Value and derivative with respect to the gross return."""
    __slots__=('v','d')
    def __init__(self,v,d=Z): self.v,self.d=v,d
    def __add__(a,b): return J(a.v+b.v,a.d+b.d)
    def __sub__(a,b): return J(a.v-b.v,a.d-b.d)
    def __mul__(a,b): return J(a.v*b.v,a.d*b.v+a.v*b.d)
    def __truediv__(a,b):
        c=a.v/b.v
        return J(c,(a.d-c*b.d)/b.v)
def check(lo,hi,core):
    r=I(lo,hi)
    g=I(growth_at(lo).l,growth_at(hi).u)
    if core:
        v=lambda x:x.v
        y=list(map(J,Y))
        z,o=J(Z),J(O)
        g,r=J(g,B*g/r),J(r,O)
        d,t=J(D),J(target)
    else:
        v=lambda x:x
        y,z,o,d,t=Y,Z,O,D,target
    rp=[o,r,r*r,r*r*r]
    gp=[o,g,g*g,g*g*g]
    @lru_cache(None)
    def block(start,end):
        # start inclusive, end exclusive. The proposed block consumes C*g^i.
        n=end-start
        if n==1: return y[start],y[start],z
        den=sum((rp[n-1-j]*gp[j] for j in range(n)),z)
        num=sum((rp[n-1-j]*y[start+j] for j in range(n)),z)
        c=num/den
        assets=z
        for k in range(n-1):
            a=z
            for j in range(k+1):
                for h in range(k+1,n):
                    a=a+(y[start+j]*gp[h]-y[start+h]*gp[j])*rp[k-j+n-1-h]
            if v(a).u<0: return None
            assets=assets+a
        return c,c*gp[n-1],assets/den
    kept=0
    for mask in range(8):
        start=0
        prev=z
        total=z
        for end in range(1,5):
            if end<4 and not (mask & (1<<(end-1))): continue
            parts=block(start,end)
            if parts is None: break
            initial,final,saved=parts
            if v(prev*g).l>v(initial).u: break
            if not start: head=initial
            prev=final
            total=total+saved
            start=end
        else:
            if v(prev*g).u>=min(v(head).l,q(3,4).l) or (v(g)*q(3,4)).u>=v(head).l:
                return False
            kept+=1
            f=(r-d)*total-t
            if core:
                if mask!=0 or f.d.l<=0: return False
            elif hi<R0.l:
                if f.u>=0: return False
            else:
                assert lo>R0.u
                if f.l<=0: return False
    assert kept>0
    return True
def verify(left,right,core):
    counts=Counter()
    def split(lo,hi,depth):
        if check(lo,hi,core):
            counts[depth]+=1
        else:
            if depth>=48: raise RuntimeError((lo,hi))
            mid=(lo+hi)//2
            assert lo<mid<hi
            split(lo,mid,depth+1)
            split(mid,hi,depth+1)
    split(q(left,1000000).l,q(right,1000000).u,0)
    print('R in [%s,%s]/1000000: %s leaves, maximum depth %s'%(left,right,sum(counts.values()),max(counts)),flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    verify(28137,51449,False)
    verify(51449,51451,True)
    verify(51451,80000,False)
    print('PASS: unique stationary clearing at 1029/20000.')
