"""Outward interval check for the squared wealth multiplier. Standard library."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'paper2_inputs'/'benchmark'))
from bounds import load,interp,Q
from tails import tails,D as mass
from math import isqrt
from bisect import bisect_right
from functools import lru_cache
if not __debug__:raise RuntimeError('enable assertions')
N=10**14
assert Q==N
class I:
 __slots__=('l','h')
 def __init__(s,l,h=None):
  s.l=l;s.h=l if h is None else h
  assert s.l<=s.h
 def __add__(s,t):return I(s.l+t.l,s.h+t.h)
 def __sub__(s,t):return I(s.l-t.h,s.h-t.l)
 def __neg__(s):return I(-s.h,-s.l)
 def __mul__(s,t):
  if s.l>=0 and t.l>=0:return I(s.l*t.l//N,-(-s.h*t.h//N))
  z=s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h
  return I(min(z)//N,-(-max(z)//N))
 def __truediv__(s,t):
  assert t.l>0
  return s*I(N*N//t.h,-(-N*N//t.l))
 def sq(s):
  x=s.l*s.l;y=s.h*s.h
  return I((0 if s.l<=0<=s.h else min(x,y))//N,-(-max(x,y)//N))
 def rt(s):
  assert s.l>=0
  return I(isqrt(s.l*N),1+isqrt(s.h*N))
def num(k):return I(k*(N//1000))
one=num(1000);two=num(2000);four=num(4000);a=num(360)
R=I(103900*N//100000,103902*N//100000);d=num(920);g=(num(960)*R).rt()
S=I(N*9//16)/(R-d)
k=num(7);tau=num(960);m=num(41)
brackets=[load(2,x) for x in [103900,103902]]
def bounds(i,x):
 L,U=brackets
 dev=-(-x//50000)
 return I(interp(U[0],U[i+1],x)-dev,interp(L[0],L[i+3],x,True)+dev)
def cbox(i,y):return I(bounds(i,y.l).l,bounds(i,y.h).h)
eps=N//10000
def wide(x,d=eps): return I(x.l-d,x.h+d)
def transport(i,s):
 p=num(900-800*i)
 H=wide(cbox(1,s))/wide(cbox(0,s))
 def endpoint1(t):
  q=p*I(t).sq()
  return (one-p+num(1500)*q)/((one-p+q)*(one+num(1250)*p).rt())
 def endpoint2(t):
  return (one-p+p*I(t))/(one-p+p*I(t).sq()).rt()
 return [I(endpoint2(H.h).l),I(min(N,endpoint1(max(N,H.l)).l))]
@lru_cache(None)
def price(y):
 x=N+y;l=N//2;u=2*N
 w=x**9*N**16
 while u-l>1:
  h=(l+u)//2
  if h**25<=w:l=h
  else:u=h
 assert l**25<=w<u**25
 wage=I(l,u);z=wage/I(x)
 if y==0:return a,one-a,z
 return ((wage-one)/I(y),(one-z)/I(y),z) if y>0 else ((one-wage)/I(-y),(z-one)/I(-y),z)
def prices(j,l):
 f,e,z=[I(lo.l,hi.h) for lo,hi in zip(price(l),price(j))]
 v=I(j,l);r=d+(R-d)*z;e=(R-d)*e
 rho=N//1000000
 RR=wide(R,rho)
 gg=(num(960)*RR).rt()
 e=wide(e,rho)
 return wide(v,rho),wide(f,rho),e,r,(r*gg,(RR*r).rt()*gg),e*tau*S/two
def attempt(b0,b1,i,pr):
 b=I(b0,b1)
 c=cbox(i,b);ell=num(800+400*i)
 L=bounds(i,b1);U=bounds(i,b0)
 delta=I(((R-one)*I(b1)+ell-L).l,((R-one)*I(b0)+ell-U).h)
 s0=b+delta
 s=I(max(0,s0.l),min(110*N,s0.h))
 b=I(max(0,b.l-eps),b.h+eps)
 c=wide(c)
 delta=wide(delta,2*eps)
 h=one+m*b;H=h.sq()
 t=m*delta/h
 diff=t*(two+t)
 U=one+diff
 P=transport(i,s)
 V=one-tau*c.sq()/H
 scale=H/(c*c.sq())
 ans=0
 for v,f,e,r,T,gain in pr:
  M=f*ell-e*b
  slope=num(1500)*v/c
  for j in (0,1):
   K=k*U*P[j]
   A=U+K
   B=-r*(diff+two*K)+e*V*v*(one if j else num(500))
   C=K*r.sq()-k*T[j]
   F=K*M.sq()
   E=two*K*r*M+e*c*V*num(500)
   D=-(U+two*K)*M
   if C.l<=0:return None
   if v.l>0:
    qmax=b/v
    adj=E-B*D/(two*A)-two*(C-B.sq()/(four*A))*qmax
    pen=I(max(0,adj.l))
    E=E-pen
    F=F-pen*qmax
   fourC=four*C
   A2=A-B.sq()/fourC
   D2=D-B*E/(two*C)
   F2=F-E.sq()/fourC
   bb=four*A2-two*D2*slope
   cc=D2.sq()-four*A2*F2
   det=bb.sq()-four*slope.sq()*cc
   if min(A2.l,bb.l,det.l)<=0:return None
   if cc.h>0:
    ans=max(ans,(scale*two*cc/(bb+det.rt())/gain).h)
 return ans
def run(cap=240,step=5,stepb=50):
 print("grid",*range(-35,cap,step),cap)
 pr=[prices(j*N//1000,min(j+step,cap)*N//1000) for j in range(-35,cap,step)]
 B=list(range(0,30*N,N*stepb//1000))+list(range(30*N,110*N,N*stepb//250))+[110*N]
 costs=[[],[]]
 for i in range(2):
  for l,h in zip(B,B[1:]):
   c=attempt(l,h,i,pr)
   assert c is not None,(i,l/N,h/N)
   costs[i].append(c)
 print('maxima',*[max(x)/N for x in costs],flush=True)
 l,low,_=tails(2,0,0,4);u,up,_=tails(2,1,1,4)
 n=0
 for i in range(2):
  z=0;p=0;tot=0
  for x,w in zip(l,low[i]):
   while w:
    while p==0:p=up[i][z];z+=1
    y=u[z-1]
    a=min(len(B)-2,bisect_right(B,x//4)-1)
    b=min(len(B)-2,bisect_right(B,y//4)-1)
    assert a<=b
    k=min(w,p);w-=k;p-=k
    tot+=max(costs[i][a:b+1])*k
  n+=tot
  print('state',i,tot/(N*mass))
 print('upper cost share',n/(N*mass))
 assert n*100<90*N*mass
if __name__=='__main__':
 import sys
 run(*map(int,sys.argv[1:]))
