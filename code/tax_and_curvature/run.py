"""Tax introduction, and productivity changes at risk aversion two and three.
Run python3 -B code/tax_and_curvature/run.py (Python 3.10+, standard library, g++ with C++17 and static
libraries). The thirteen files of Paper 2 listed below are read from
code/paper2_inputs/benchmark; code/fetch_paper2_inputs.py puts them there."""
import hashlib,os,sys,subprocess as sp,platform,tempfile,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
if not __debug__: raise SystemExit("Do not disable assertions")
os.chdir(Path(__file__).resolve().parent)
os.environ.pop('PYTHONOPTIMIZE',None)
os.environ['PYTHONDONTWRITEBYTECODE']='1'
t0=time.monotonic()
out=Path(__file__).resolve().parents[2]/'outputs'/'tax_and_curvature';out.mkdir(parents=True,exist_ok=True)
PAPER2={
 'bounds.py':'9453076cab8594f8cab4957a62d5de3f43edbadb9b7c642912fac2afec222014',
 'energy.py':'1c370a6d7c82e69e0eee8153d7ffaa68fbd1f5104f5083889560ff7a208d54c8',
 'law.py':'d91b603b3aeb8a95a378d749bfcef6d27a164a9f84a206ef1a0992590ccbcb6c',
 'local.py':'aab4dce2779dbd48bb3e78792adacfa5d8498861ed742f9baf4b78f1376eeac6',
 'q3_0.txt':'c1967a7ca3916244ad48111d74145d3b14d3d719d563a3fd956589dfaf3f80ba',
 'q3_1.txt':'69cc97540f6827f84bbff346b9495634ae682f23f239b0862528e0da29df4c4d',
 'R2_103900.txt':'ebe9d86f2db959bdf6efde3462d030726f451f1f7ed2945075b8f029a6d71bb3',
 'R2_103902.txt':'4f3612344d4b55e2c887c1e3c0f9baf557f99e8b81bc706bce78ceaa9e0459ba',
 'R3_103733.txt':'92c91ee075fb24b7c57dc8c9e35310b183bc42ced1e0157ada06e3715a378511',
 'R3_103736.txt':'7d892a3a9105bad094a2736fe4189e9f009196533ac722d776b53723d840aeb8',
 'tails.py':'c52c3d5ac0df1a422059e51e9daaefc30c2c6edfe321b09b64d0c75fa82a9f0b',
 'tails2_004.txt':'2e7012e0e195d558bd323aba75748a83769d02f021e1d68e31fcdd6d2f14587a',
 'tails2_114.txt':'f60c3495a241d22ba7e4f9bc64d8ce2bea2a45b0c8c1d5a6714aa4f249c278d3',
}
def inputs():
    for name,code in PAPER2.items():
        path=Path('../paper2_inputs/benchmark')/name
        if not path.is_file(): raise SystemExit('Missing '+str(path)+'. Run python3 code/fetch_paper2_inputs.py first.')
        if hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()!=code: raise SystemExit('Unexpected content in '+str(path))
def run(job):
    key,src,*args=job
    start=time.monotonic()
    path=Path(src)
    with tempfile.TemporaryDirectory() as d:
        if path.suffix=='.cpp':
            exe=Path(d)/key
            sp.run(['g++','-std=c++17','-O3','-static','-ffp-contract=off','-ftrapv',str(path),'-o',str(exe)],check=True)
            cmd=[str(exe)]
        else:cmd=[sys.executable,'-B',str(path)]
        r=sp.run(cmd+args,stdout=sp.PIPE,stderr=sp.PIPE)
        log=r.stdout
        if key in ('corridor','tax_corridor'):
            if log.split()!=path.with_suffix('.witness').read_bytes().split():
                print(key,r.stderr.decode()[-500:])
                raise RuntimeError('corridor witness mismatch')
            log=b'All blocks reproduced and verified.\n'
        (out/(key+'.txt')).write_bytes((log+r.stderr).replace(b'\r\n',b'\n'))
        if r.returncode:print(key,r.stderr.decode()[-1000:])
        r.check_returncode()
    msg=f'{key} {time.monotonic()-start:.2f} s'
    print(msg,flush=True)
    return msg
jobs=[('bounds3','corridor_b.py','3'),('bounds2','corridor_b.py','2'),('taxbounds','taxcorr_b.py'),('corridor','corridor.cpp'),('tax_corridor','tax_corridor.cpp')]
jobs.extend((x,x+'.py') for x in ['radial_b','radial_a','g2b','g2a','g3a','g3b'])
jobs.extend([('householdsA','tax/envelope.py'),('householdsB','tax/independent.py')])
jobs.extend((x,'tax/'+x+'.cpp','tax/box.txt','tax/fee.txt') for x in ['energy','independent'])
if __name__=='__main__':
    inputs()
    if len(sys.argv)>1: jobs=[j for j in jobs if j[0] in sys.argv[1:]]
    with ThreadPoolExecutor(max_workers=6) as pool:
        info=list(pool.map(run,jobs))
    if len(sys.argv)==1:
        for x in ['coverage','margin_a','margin_b']:
            info.append(run((x,x+'.py')))
        info.extend([sys.version,platform.platform(),sp.check_output(['g++','--version']).decode().splitlines()[0],f'Total {time.monotonic()-t0:.2f} s'])
        (out/'run.txt').write_text('\n'.join(info)+'\n',newline='\n')
        print("All checks passed.")
