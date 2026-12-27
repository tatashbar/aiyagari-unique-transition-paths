"""Verify all certificates offline. No files in results are inputs."""
from pathlib import Path
import os, sys, shutil, platform, subprocess as sp, time, tempfile
from concurrent.futures import ThreadPoolExecutor as Pool
if not __debug__: raise RuntimeError("Assertions are required")
root=Path(__file__).resolve().parent
os.chdir(root)
os.environ.pop('PYTHONOPTIMIZE',None)
os.environ["PYTHONDONTWRITEBYTECODE"]="1"
out=root/"results"
out.mkdir(exist_ok=True)
start=time.monotonic()
stats=[]
def job(label,cmd,wd=root,source=None,compare=None):
    t=time.monotonic()
    src=(source.open('rb') if source else sp.DEVNULL)
    try:
        with (out/(label+'.txt')).open('wb') as f:
            z=sp.run(cmd,check=True,cwd=wd,stdin=src,stderr=f,stdout=(sp.PIPE if compare else f))
            if compare:
                assert z.stdout.split()==compare.read_bytes().split()
                f.write(b"Witness verified.\n")
    finally:
        if source:src.close()
    report=f'{label} {time.monotonic()-t:.2f} s'
    stats.append(report)
    print(report,flush=True)
py=[sys.executable,'-B']
def centersA():
    job('runA',py+['w1/run.py',out])
def centersB():
    job('directB',py+['w3/run.py','4'])
    for table,file in [('centerB','mesh.txt'),('midB','mid.txt')]:
        job(table,py+['w3/mesh_b.py','w1/'+file,'4'])
def corridor():
    job('corridor',[tmp/'corridor'],compare=Path('old/corridor.witness'))
    job('corridorB',py+['old/corridor_b.py','2'])
def band(n):
    d=tmp/('case'+str(n))
    w=d/'aim2'
    w.mkdir(parents=True)
    shutil.copyfile('bands/'+str(n),w/'band')
    key=str(n)
    job('dynamicA'+key,[tmp/'dynamic'],w,w/'band')
    tests=[
      ('dynamicB',py+['B/dynamic_b.py',w],root),
      ('initialA',[tmp/'start'],d),
      ('initialB',py+['B/negcost.py',w],root),
      ('derivativeA',[tmp/'derivative']+'.12 .010 .09 .042 1 200 0'.split()+[('8' if n<3 else '18'),'.005','.11'],d),
      ('derivativeB',[tmp/'negative',w],root),
      ('globalA',[tmp/'global'],d),
      ('globalB',[tmp/'global_b',w],root)]
    with Pool(4) as pool:
        for f in [pool.submit(job,label+key,cmd,wd) for label,cmd,wd in tests]:f.result()
    job('coverB'+key,py+['B/coverage_b.py',out/('globalB'+key+'.txt'),w])
    shutil.rmtree(d)
def checks():
    corridor()
    for n in [1,2,3,4]:band(n)
if __name__=='__main__':
    if not all(Path('w1',name).exists() for name in ('mesh.txt','mid.txt')):
        job('tables',py+['make_mesh.py'])
    with tempfile.TemporaryDirectory() as a:
        tmp=Path(a).resolve()
        for src in ['old/corridor','A/dynamic','A/start','A/derivative','A/global','B/negative','B/global_b']:
            opts=['g++','-std=c++17','-static','-ffp-contract=off','-O3']
            if src in ['old/corridor','A/dynamic','B/global_b']:opts+=['-ftrapv']
            sp.run(opts+[src+'.cpp','-o',tmp/Path(src).name],check=True)
        with Pool(3) as pool:
            for f in [pool.submit(fun) for fun in (checks,centersA,centersB)]:f.result()
    job("coverage",py+["check.py"])
    job("summary",py+["check_results.py"])
    stats.extend([sys.version,platform.platform(),sp.check_output(['g++','--version']).decode().splitlines()[0],f'Total {time.monotonic()-start:.2f} s'])
    (out/'times.txt').write_text('\n'.join(stats)+'\n')
    print('All checks passed.')

