"""Stationary exclusion by polynomial signs, exact rational arithmetic."""
from fractions import Fraction as F
from math import comb
if not __debug__: raise RuntimeError("Assertions required")
b,g,d=map(F,['.42','.147','.028137'])
r=g*g/b
A=[0,F('.01'),F('.004'),F('.995')*b*g,0]
Y=[g**i+A[i+1]-r*A[i] for i in range(4)]
T=(r-d)*sum(A)
l,u=F('.108'),F('.184')
Rmax=F('.08')
assert l*l<b*d<g*g<b*Rmax<u*u
assert (Rmax-d)*(F('.183')*Y[0]-Y[1])/(Rmax+F('.183'))>T and F('.183')**2<b*Rmax
assert min(Y[i]/u**i for i in range(3))>F('.5')
assert Y[2]/(2*b*u)>F('.5') and u/b<F('.5')
assert sum(y*Rmax**(3-i) for i,y in enumerate(Y))<F('.011')
assert g*Y[0]<Y[1] and l*Y[2]>Y[3]>0 and Y[2]/(1+l/b)<sum(A)
assert (g*g/b-d)*sum(A)==T and sum(A)==F('.0754313')
def poly(x,i):
    R=x*x/b
    D=sum(x**(t-i)*R**(3-t) for t in range(i,4))
    N=sum(Y[t]*R**(3-t) for t in range(i,4))
    s=0;w=0
    for j in range(i,3):
        w=R*w+Y[j]*D-x**(j-i)*N
        s+=w
    return (R-d)*s-T*D
def coeff(i):
    # P has degree <= 2(3-i)+2(2-i)+2. Interpolate at consecutive integers.
    n=12-4*i
    values=[poly(F(t),i) for t in range(n+1)]
    p=[F(0)]*(n+1);v=[F(1)]
    for j in range(n+1):
        for k,a in enumerate(v):p[k]+=values[0]*a
        v=[(a-j*c)/(j+1) for a,c in zip([0]+v,v+[0])]
        values=[y-x for x,y in zip(values,values[1:])]
    return p
def translate(p,low):
    return [sum(p[i]*comb(i,k)*low**(i-k) for i in range(k,len(p))) for k in range(len(p))]
p=coeff(0)
v=[p[-1]]
for c in p[-2:0:-1]:v.insert(0,c+g*v[0])
assert p[0]+g*v[0]==0
a=translate(v,l)
print('Full spell quotient at .108 + z',*[str(z) for z in a])
assert all(z>=0 for z in a) and a[0]>0
p=translate(coeff(1),l)
w=[sum(a*(g-l)**i*comb(8-i,k-i) for i,a in enumerate(p[:k+1])) for k in range(9)]
print('Suffix transformed coefficients',*[str(z) for z in w])
assert max(w)<0
print('PASS stationary uniqueness by polynomial division and translation')
