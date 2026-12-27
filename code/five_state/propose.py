"""Numerical proposals only. Never used as proof. Regenerate without editing the witnesses."""
from pathlib import Path
from mpmath import mp as m
import json
m.dps=40
Q=m.mpf
b,g,d=map(Q,['.42','.147','.028137']);r=g*g/b
a=[0,Q('.01'),Q('.004'),Q('.995')*b*g,0];S=sum(a)
Y=[g**i+a[i+1]-r*a[i] for i in range(4)]
alpha=(r-d)*S/((r-d)*S+sum(Y)+Q('.375'))
print(alpha)
def E(n,x,h=1,policy=0):
 z=-S*x(n)
 for t in range(n-3,n):
  j=max(0,-t);U=a[j]*h;V=0;H=1
  for i in range(j,4):
   k=t+i;w=x(k)**alpha;R=d+(r-d)*w/x(k)
   if i>j:H*=m.sqrt(b*R)
   U=R*U+w*Y[i]+(policy*[-1000,1026,-26,0][i]*Q('.000001') if not k else 0)
   V=R*V+H
   if k==n-1:u=U;v=V
  z+=u-v*U/V
 return z
def cycle(*p):return [E(k,lambda i:p[i%2]) for k in [4,5]]
p=m.findroot(cycle,(1.034,.967));print(p)
J=m.inverse(m.jacobian(cycle,p))
def records(x):return [m.nstr(v,27) for v in x]
out=dict(cycle=records(p),inverse=[records(J[i,:]) for i in [0,1]])
print(J)
for c in ['base','transfer','1','5','10','small']:
 h=(1+Q(c if c.isdigit() else ('.1' if c=='small' else 0))/100)**(-1/(1-alpha));out[c]=[]
 for mode in range(2):
  def fun(*x):return [E(k,lambda i:([h]+list(x))[i] if i<=len(x) else p[(i+mode)%2],h,int(c=='transfer')) for k in range(1,len(x)+1)]
  sol=m.findroot(fun,tuple(p[(i+mode)%2] for i in range(1,14)))
  print(c,mode,sol[0],sol[12]-p[(13+mode)%2],flush=True)
  out[c].append(records([h]+list(sol)))
dest=Path(__file__).resolve().with_name('proposed.json')
dest.write_text(json.dumps(out,indent=2)+'\n')
print('Matches saved proposals',out==json.loads(Path(__file__).with_name('centers.json').read_text()))
