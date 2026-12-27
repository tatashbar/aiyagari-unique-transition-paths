from egmproof import *
from pathlib import Path
base_dir=Path(__file__).resolve().parent
N=60;M=9000;unit=P//2500
assert unit*2500==P and Q(unit*M,P)<K*min(ell)
assert A==[i*unit for i in range(M+1)]
def ceil(x):return -((-x.numerator)//x.denominator)
def threshold(V,Z):
 p=beta*R(Z)
 def grow(a,b):
  return (10*a*b*p.denominator+(9*b+a)*p.numerator-1)//((9*b+a)*p.numerator)
 return [[x+grow(a,b) for x,a,b in zip(A,V[i],V[1-i])] for i in range(2)]
def cash(v,up):
 r=R(v,up);W=wage(v)[up]
 rn=r.numerator;rd=r.denominator
 ax=[(x*rn+(rd-1 if up else 0))//rd for x in A]
 return [[m+x for x in ax] for m in [(ceil if up else floor)(y*P*W) for y in ell]]
def superc(Z):
 name=base_dir/('cap%d.txt'%int(Z*100000))
 m=cash(Z,True);l=cash(Z,False)
 rows=list(zip(*[list(map(int,s.split())) for s in name.read_text().splitlines()]))
 assert len(rows)==2 and len(rows[0])==len(A)
 assert all(0<=j<=M for row in rows for j in row)
 V=[[a-A[j] for a,j in zip(row,q)] for row,q in zip(m,rows)]
 assert min(map(min,V))>0
 D=threshold(V,Z)
 for row,q,land in zip(D,rows,l):
  assert all(j==0 or row[j]<=a for a,j in zip(land,q))
  for i in range(1,len(row)):row[i]=max(row[i],row[i-1])
 return D
DEN=10**22
def laws(D,b,depth=N):
 prev=[{0:DEN//2},{0:DEN//2}]
 all_laws={}
 for i in range(depth,0,-1):
  all_laws[i]=prev
  if i==1:break
  v=b[i]
  if v==1: # do not use any wealth from earlier, unforced dates
   prev=[{0:DEN//2},{0:DEN//2}]
   continue
  assert v>=1
  r,w=R(v),wage(v)[0]
  rn=r.numerator;rd=r.denominator
  next_states=[{},{}]
  for st,(law,row,y) in enumerate(zip(prev,D,ell)):
   m=int(P*w*y)
   for k,p in law.items():
    j=max(0,bisect.bisect_right(row,m+A[k]*rn//rd)-1)
    for l,z in enumerate(next_states):z[j]=z.get(j,0)+p*(9 if l==st else 1)
  for z in next_states:
   for j,p in z.items():z[j]=p//10
   z[0]=z.get(0,0)+DEN//2-sum(z.values())
   assert z[0]>=0
  prev=next_states
 return all_laws
def residualLaw(S,v,x,law):
 r=R(v);rn=r.numerator;rd=r.denominator;w=wage(v)[0]
 C=G=0
 for row,y,state in zip(S,ell,law):
  m=int(P*w*y)
  for j,p in state.items():
   a=A[j];C+=p*interp(row,m+a*rn//rd)
   G+=p*a
 assert Q(G,P*DEN)<K
 return F(v,1)-Q(C,P*DEN)/K-(1-beta)*r*(v-Q(G,P*DEN)/K)-x
def old_law():
 # 60 advances from zero under constant lower stock 1.015 and cap 1.016
 return laws(superc(Q('1.016')),[Q('1.015')]*(N+2),N+1)[1]

def dominates(initial,synthetic):
 # For each labor state, compare strict CDFs immediately before each
 # positive-probability synthetic atom. Use 0.86 times initial wealth.
 for i in range(2):
  assert sum(initial[i].values())==sum(synthetic[i].values())==DEN//2
  vals=sorted(initial[i].items())
  j=ci=cs=0
  for k,p in sorted(synthetic[i].items()):
   while j<len(vals) and 86*vals[j][0]<100*k:
    ci+=vals[j][1]
    j+=1
   assert ci<=cs
   cs+=p

def attempt(Z,U,initial):
 D=superc(Z)
 B=[U]+[Q(1)]*N  # 1 is a sentinel for unforced, use zero wealth
 Vt=path(U)
 name=base_dir/('forced%d.txt'%int(Z*100000))
 lines=[list(map(Q,line.split())) for line in name.read_text().splitlines()]
 for k,row in enumerate(lines):
  assert 0<len(row)<=N
  W=laws(D,B)
  for state_law in W.values():dominates(initial,state_law)
  if k+1==len(lines):assert min(row)>Q('1.101')
  V=Vt
  x=U
  for i,a in enumerate(row,1):
   S=endogenous(V,x)
   assert Q('1.033')<a<=Z
   assert residualLaw(S,a,x,W[i])<0
   if a==Z:
    assert k+1==len(lines) and i==len(row)
    print('PASS cap',float(U),'from',float(Z),'in',k+1,'rounds,',sum(map(len,lines)),'predecessors and',N*(k+1),'joint-law comparisons')
    return True
   B[i]=max(a,B[i]);V=evalC(S,B[i]);x=B[i]
 raise AssertionError('No contradiction')
