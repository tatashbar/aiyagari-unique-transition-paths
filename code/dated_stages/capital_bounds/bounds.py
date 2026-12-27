"""Exact integer-power enclosures and independent interval arithmetic for the
capital corridor. Python >= 3.9, no third-party dependencies.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import floor
if not __debug__: raise RuntimeError
beta=Q('.96')
d=Q('.92')
alpha=Q('.36')
m=1/beta-d
b=m/alpha
K=alpha/((1-alpha)*m)
h=Q('.87')
cap=Q('1.42')
grid=10**12
@lru_cache(None)
def wage(x):
 assert 1<=x<=2
 n=x.numerator**9*grid**25; den=x.denominator**9
 l=grid;u=2*grid
 while l+1<u:
  k=(l+u)//2
  if k**25*den<=n:l=k
  else:u=k
 assert l**25*den<=n<u**25*den
 return Q(l,grid),Q(u,grid)
def T(x): return 1+h*(min(cap,x)-1)
def R(x,j=0):return d+m*wage(x)[j]/x
def F(x,j=0):return d*x+b*wage(x)[j]
def verify_tangent():
 # derivative lower bound for beta R(T(x))(F(x)-T(x))-F(T(x))+T(T(x))
 assert T(1)==1 and d>h and (1+beta)*R(T(cap))-h>1
 for k in range(420):
  x=1+Q(k,1000); y=x+Q(1,1000)
  a=T(x); z=T(y)
  L=-beta*(1-alpha)*m*h*wage(a)[1]/a**2*(F(y,1)-z)+beta*R(z)*(R(y)-h)-h*R(a,1)+h*h
  assert L>Q('.001')
 assert y==cap
 print('PASS: tangent estimate on [1,1.42]')
def H(u,v):return 10*u*v/(9*v+u)
def floorGrid(x):return Q(floor(x*grid),grid)
def costs(x):
 path=[x]
 for t in range(90):path.append(floorGrid(T(path[-1])))
 low=high=Q('.8')
 for z in path[-2::-1]:
  w=wage(z)[0]
  r=R(T(z),1)
  low,high=[floorGrid(min(y*w,(1-beta)*y*w+H(l,u)/r)) for y,l,u in ((Q('.8'),low,high),(Q('1.2'),high,low))]
 return (low+high)/2
def verify_cap():
 assert (m/(Q('1.04044')-d))**25<cap**16 and Q('1.04049')<1/beta
 x=Q(1)
 while x<cap:
  z=min(x+Q('.002'),cap)
  f=F(z,1)-(1-beta)*R(z,1)*z-costs(x)/K
  assert f<cap
  x=z
 print('PASS: capital envelope on [1,1.42]')
if __name__=='__main__':
 verify_tangent();verify_cap()
