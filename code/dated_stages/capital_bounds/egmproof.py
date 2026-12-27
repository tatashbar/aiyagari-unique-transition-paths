from bounds import *
import bisect
P=10**10
A=[j*P//2500 for j in range(9001)]
ell=[Q('.8'),Q('1.2')]
def D(V,z):
 p=beta*R(z,1)
 return [[(10*a*b*p.denominator)//((9*b+a)*p.numerator) for a,b in zip(V[i],V[1-i])] for i in range(2)]
def interp(s,x):
 i=bisect.bisect_left(s,x)
 if i==0:return x
 if i==len(s):return s[-1]-A[-1]+(x-s[-1])//25
 return x-A[i-1]-((A[i]-A[i-1])*(x-s[i-1])+s[i]-s[i-1]-1)//(s[i]-s[i-1])
def endogenous(V,z):
 ans=[[a+b for a,b in zip(A,row)] for row in D(V,z)]
 assert all(all(t>s>0 for s,t in zip(row,row[1:])) for row in ans)
 return ans
def evalC(S,v):
 r=R(v);w=wage(v)[0];m=[int(P*w*y) for y in ell]
 return [[interp(row,x*r.numerator//r.denominator+Y) for x in A] for Y,row in zip(m,S)]
def path(B):
 l=[B]
 for j in range(140):l.append(floorGrid(T(l[-1])))
 V=[[4*P//5+x//25 for x in A]]*2
 for v,z in zip(l[-2::-1],l[:0:-1]):
  V=evalC(endogenous(V,z),v)
 return V
def residual(S,v,x):
 l=sum(interp(row,int(P*wage(v)[0]*y)) for row,y in zip(S,ell))
 return F(v,1)-(1-beta)*R(v,1)*v-Q(l,2*P)/K-x
