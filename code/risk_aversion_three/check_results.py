"""Independent checks of coverage and the final inequalities."""
from fractions import Fraction as Q
from pathlib import Path as P
import sys,subprocess,os
if not __debug__:raise SystemExit("Enable assertions")
os.chdir(P(__file__).resolve().parent)
R='../../outputs/risk_aversion_three/'
def lines(k):return P(R+k+'.txt').read_text().splitlines()
def band(f):
 a,*d=[list(map(int,l.split())) for l in P(f).read_text().splitlines()]
 assert len(d)==97 and all(l<h for l,h in d)
 return a,[(U+l*1000,U+h*1000) for l,h in d]
U=10**12
a,b=band("band")
assert a==[984,1016,36000000]
for t,(lo,hi) in enumerate(b):
 assert U-lo==hi-U==1560000000+1000*((16000000*95**t+100**t-1)//100**t)
rect={j:[] for j in range(1,97)}
for row in lines('derivativeA'):
 if row.startswith('price '):
  _,t,l,h,n=row.split()
  rect[int(t)].append((Q(float.fromhex(l)),Q(float.fromhex(h)),int(n)))
for j,x in rect.items():
 lo,hi=b[j]
 edge=Q(lo,U)
 for l,h,n in x:
  assert len(x)==n and l<=edge<h
  edge=h
 assert edge>=Q(hi,U)
 if j<96:
  k=lo
  for l in range(lo,hi,8*10**9):
   assert k==l
   k=min(hi,l+8*10**9)
  assert k==hi
assert lines('derivativeA')[-1].strip()=='PASS'
assert lines('derivativeB')[-1].startswith('All derivative tests pass')
assert lines('corridorB')[-1].endswith('3 71/50')
assert P(R+'corridor.txt').read_text()==P('old/corridor.witness').read_text()
assert Q('.989893')**25*Q('1.016')**16>=1 and Q('1.010376')**25*Q('.984')**16<=1
def fees(f,s):
 B=max(Q(l.split()[-1]) for l in f if l.startswith(('B ','Initial B')))
 M=max(Q(l.split()[-1]) for l in f if l.startswith('epoch ' if s=='A' else 'Worst charge'))
 return B,M
for s in 'AB':
 n='global'+s
 subprocess.run([sys.executable,s+'/coverage_'+s.lower()+'.py',R+n+'.txt','.'],check=True)
 r=[int(l.split()[l.split().index('upper/1e9')+1]) for l in lines(n) if l.startswith('epoch ')]
 assert len(r)==7 and max(r)<=934000000
 B,M=fees(lines('initial'+s),s)
 assert B<Q('21.535') and M<Q('.26257')
 print(s,'B',float(B),'M',float(M),'rival',max(r)/1e9)
scales=[]
for label,file,num,alist in [('direct','g1/example.txt',2,[101,99]),('mesh','g1/mesh.txt',129,[]),('mid','g1/mid.txt',128,[]),('outer','diagnostics/outer.txt',6,[110,90,105,95,102,98])]:
 raw=P(file).read_text().splitlines()
 A=[l.split() for l in lines(label+'A') if 'total ' in l]
 C=[l.split() for l in lines(label+'B') if l.startswith('row ')]
 assert len(A)==len(C)==len(raw)==num
 cap=Q({'outer':'.000078','direct':'.000067'}.get(label,'.000090'))
 for i,text in enumerate(raw):
  z=list(map(int,text.split()))
  assert len(z)==700 and int(A[i][0])==i+1 and int(C[i][1])==i and int(C[i][3])==U+z[0]
  assert Q(A[i][-1])+Q('1e-11')<cap and Q(C[i][-1])/U<cap
  if alist:
   u=Q(100,alist[i])**25
   assert Q(U+z[0]-1,U)**16<u<Q(U+z[0]+1,U)**16
  else:scales.append(z[0])
  outer=label=='outer'
  if outer:
   p='up' if z[0]<0 else 'lower'
   (a,c,_),box=band('diagnostics/broad/'+p)
   assert (a,c)==((861,1000) if p=='up' else (1000,1180))
  else:a,c,box=984,1016,b
  assert a*10**9+bool(alist)<=U+z[0]<=c*10**9-bool(alist)
  D=1540000000 if outer else 1560000000
  for j in range(1,701):
   l,h=box[min(j,96)]
   assert l+D<=U+(z[j] if j<700 else 0)<=h-D
 print(label,num,max(float(l[-1]) for l in A),max(int(l[-1]) for l in C)/U)
assert sorted(scales)==list(range(-16*10**9,16*10**9+1,125000000))
for tag,m,k,d,rho,delta in [('direct','.26257','21.535',1560,67,0),('mesh','.26257','21.535',1560,90,62.5),('up','.29932','25.242',1540,90,62.5),('lower','.31134','21.551',1540,90,62.5)]:
 if tag in ('up','lower'):
  for side in 'AB':
   B,M=fees(lines('fee'+side+tag),side)
   assert B<Q(k) and M<Q(m)
 value=Q('.3456')*(1-Q(rho,d))-Q(m)-Q(k)*(Q(delta)/d)**2
 print(tag,'budget',float(value))
 if tag in ('direct','mesh'):assert value>Q('.0681' if tag=='direct' else '.0285')
print('PASS')
