"""Second certificate for scale coverage and budgets, using integer arithmetic."""
from pathlib import Path
import os
if not __debug__:raise SystemExit('Enable assertions')
os.chdir(Path(__file__).resolve().parent)
U=10**12
B=[tuple(int(z)*1000 for z in row.split()) for row in Path('band').read_text().splitlines()[1:]]
G=[]
def profiles(file):
 return [list(map(int,r.split())) for r in Path(file).read_text().splitlines()]
rows=profiles('g1/mesh.txt')+profiles('g1/mid.txt')
for v in sorted(rows):
 assert len(v)==700
 G.append((v[0]-62500000,v[0]+62500000))
for v in rows+profiles('g1/example.txt'):
 for i,(l,h) in enumerate(B[1:],start=1):
  y=v[i:i+1] if i<96 else v[96:]+[0]
  assert min(y)-l>=1560000000 and h-max(y)>=1560000000
end=-16*10**9
for start,stop in G:
 assert start<=end<stop
 end=stop
assert end>=16*10**9 and len(G)==257
for multiplier,row in zip((101,99,110,90,105,95,102,98),profiles('g1/example.txt')+profiles('diagnostics/outer.txt')):
 assert (U+row[0]-1)**16*multiplier**25<U**16*100**25<(U+row[0]+1)**16*multiplier**25
assert 99**25*1016**16>=100**25*1000**16 and 101**25*984**16<=100**25*1000**16
for tag,radius,error,delta,mu,bound,floor in [('direct',3120,134,0,262570,21535000,68100),('mesh',3120,180,125,262570,21535000,28500),('up',3080,180,125,299320,25242000,-15494),('lower',3080,180,125,311340,21551000,-21434)]:
 # Units of 0.5e-6 for the three lengths and 1e-6 for costs.
 L=345600*(radius-error)*radius-mu*radius**2-bound*delta**2
 assert L>floor*radius**2
 if tag in ('up','lower'):assert L<0
 print(tag,L//radius**2,'millionths')
print('PASS scale coverage, priced dates and budgets')
