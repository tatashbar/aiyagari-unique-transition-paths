"""Regenerate the complete verification in an empty working directory."""
from pathlib import Path
import os, subprocess as sp, sys, tempfile, shutil, time
from concurrent.futures import ThreadPoolExecutor
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent
out=root.parents[1]/'outputs'/'risk_aversion_three'
out.mkdir(parents=True,exist_ok=True)
os.chdir(root)
os.environ.pop('PYTHONOPTIMIZE',None)
jobs=max(1,min(5,int(os.environ.get('JOBS','3'))))
py=sys.executable
st=time.monotonic()
def run(cmd,cwd=None,log=None,source=None,diag=False):
 print(' '.join(map(str,cmd)),flush=True)
 with (open(log,'w') if log else open(os.devnull,'w')) as f,(open(source) if source else open(os.devnull)) as src:
  sp.run(list(map(str,cmd)),cwd=cwd,stdin=src,stderr=f if diag else None,stdout=None if diag else f,check=True)
def build(name,*files,extra=()):
 target=w/name
 run(['g++','-std=c++17','-O3','-static','-ffp-contract=off','-s','-include','cassert','-include','cfenv',*extra,*files,'-o',target])
 return target
def save(tag):return dest/(tag+'.txt')
def groups(tasks):
 with ThreadPoolExecutor(jobs) as pool:
  list(pool.map(lambda args:run(*args),tasks))
def combine(tag,names):save(tag).write_text(''.join(x.read_text() for x in names))
def centers():
 a=w/'data'
 a.mkdir()
 (a/'outer').mkdir()
 run([build('build','g1/build.cpp')],a)
 run([build('station','g1/station.cpp')],a,save('stationA'))
 fast=build('fast','g1/fast.cpp')
 run([fast,root/'g1/example.txt',1,2,1,14500,17000],a,save('directA'))
 for tag,n in [('mesh',129),('mid',128)]:
  step=(n+jobs-1)//jobs
  chunks=[(j,min(j+step-1,n)) for j in range(1,n+1,step)]
  files=[w/('chunk'+str(j)) for j,k in chunks]
  groups([([fast,root/f'g1/{tag}.txt',j,k,0,11000,13000],a,f) for (j,k),f in zip(chunks,files)])
  combine(tag+'A',files)
 run([build('extend','diagnostics/outer.cpp',extra=['-Ig1']),root/'diagnostics/outer.txt',1,6,1,14500,17000],a/'outer',save('outerA'))
 opt=['-pthread','-fopenmp-simd','-Ig1']
 b=build('verify','g3/verify.cpp','g3/bridge.cpp',extra=opt)
 for tag in ('direct','mesh','mid'):
  run([b,'g1/'+('example' if tag=='direct' else tag)+'.txt',jobs,18000 if tag=='direct' else 14000],None,save(tag+'B'))
 run([build('ext','diagnostics/ext_verify.cpp','g3/bridge.cpp',extra=opt),'diagnostics/outer.txt',jobs,18000],None,save('outerB'))
 shutil.rmtree(a)
def tables():
 run([build('corridor','old/corridor.cpp',extra=['-ftrapv'])],None,save('corridor'))
 run([py,'old/corridor_b.py',3],None,save('corridorB'))
 dy=build('dyn','A/dynamic.cpp')
 start=build('start','A/start.cpp')
 for side in 'AB':
  x=w/side
  x.mkdir()
  shutil.copy('band',x)
  if side=='A':
   run([dy],x,save('dynamicA'),x/'band',True)
   run([start],x,save('initialA'))
   run([build('kd','A/derivative.cpp'),'.14','.016','.075','.041',1,200,0,2,0,'.14'],x,save('derivativeA'),None,True)
  else:
   run([build('dyn2','B/dynamic_b.cpp'),x],None,save('dynamicB'))
   run([py,'B/price.py',x],None,save('initialB'))
   run([build('kd2','B/g3.cpp'),x],None,save('derivativeB'))
  g=build('global'+side,side+'/global_'+side.lower()+'.cpp',extra=['-ftrapv'])
  epochs=[0,4,8,16,32,64,96]
  parts=[w/('epoch'+str(i)) for i in epochs]
  groups([([g,x,i],None,f) for i,f in zip(epochs,parts)])
  combine('global'+side,parts)
  run([py,side+'/coverage_'+side.lower()+'.py',save('global'+side),x],None,save('coverage'+side))
  shutil.rmtree(x)
 long=build('long','diagnostics/broad/long.cpp')
 other=build('other','diagnostics/broad/b.cpp')
 for tag in ('up','lower'):
  x=w/tag
  x.mkdir()
  shutil.copy('diagnostics/broad/'+tag,x/'band')
  run([dy if tag=='up' else long],x,w/'trial',x/'band',True)
  run([start],x,save('feeA'+tag))
  if tag=="lower":
   probe=build('probe','diagnostics/probe.cpp',extra=['-IA'])
   with save('probe').open('w') as log:
    diagnostic=sp.run([probe,'.14','.016','.075','.041','1','200','0','2','0','.14'],cwd=x,stderr=log)
    if diagnostic.returncode not in (0,3):diagnostic.check_returncode()
  run([other,x])
  run([py,'diagnostics/broad/fee.py',x],None,save('feeB'+tag))
  shutil.rmtree(x)
with tempfile.TemporaryDirectory() as td:
 w=Path(td)
 dest=w/'results'
 dest.mkdir()
 centers()
 tables()
 def unix(p):p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
 for p in dest.iterdir():unix(p);shutil.copy(p,out)
 run([py,'scale_check.py'],None,out/'scale.txt')
 run([py,'check_results.py'],None,out/'summary.txt')
 unix(out/'scale.txt');unix(out/'summary.txt')
 print((out/'summary.txt').read_text(), 'seconds',int(time.monotonic()-st))
