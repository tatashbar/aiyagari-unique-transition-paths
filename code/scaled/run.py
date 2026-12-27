"""Uniqueness and convergence from scaled stationary assets. Run python3 -B code/scaled/run.py
from the repository (Python 3.10+, standard library, g++ with C++20 and static libraries)."""
import csv,os,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from fractions import Fraction as F
if not __debug__:raise SystemExit('FAIL enable assertions')
root=Path(__file__).resolve().parent
os.chdir(root)
sys.path.insert(0,str(root))
import margin,unique
dest=root.parents[1]/'outputs'/'scaled'
dest.mkdir(parents=True,exist_ok=True)
def run(args):
    return subprocess.run(args,check=True,stdout=subprocess.PIPE,text=True).stdout
def calculate():
    checks=[]
    def report(text):
        print(text.strip(),flush=True)
        checks.append(text.strip())
    grid=margin.grid()
    report('PASS exact coverage, time weights and price secants for both stages')
    for name in ['household','stationary','gain','carry']:
        report(run([sys.executable,'-B',name+'.py','.']))
    with tempfile.TemporaryDirectory(dir=root) as folder,ThreadPoolExecutor(4) as pool:
        tmp=Path(folder)
        def compile_one(name):
            run(['g++','-O3','-ftrapv','-static','-std=c++20',name+'.cpp','-o',tmp/name])
        list(pool.map(compile_one,['energy','compare','mean','integrate']))
        report('PASS four static convergence programs built')
        def check(pair):
            tag,(file,early,*rest)=pair
            output=tmp/(tag+file.name)
            minus=tag.endswith('minus')
            size=('.034' if early else '.0018') if minus else ('.032' if early else '.0006')
            lift='G81.txt' if minus else 'G.txt'
            decay='.81' if minus else '.75'
            if tag[0]=='A':
                args=[tmp/'energy','.','k.txt',file,'.042',output,'28','-.014',lift,size,decay]
            else:
                args=[tmp/'compare','.','k.txt',lift,file,'.042',output,'28','-.014','-.014',size,decay]
            line=run(args).strip()
            assert line.startswith('PASS')
            return tag+' '+file.name+' '+line
        for text in pool.map(check,[(s,g) for g in grid for s in ('Aplus','Bplus','Aminus','Bminus')]):
            report(text)
        def mean(tag):
            cmd=[tmp/'integrate','.'] if tag=='A' else [tmp/'mean','.','3500']
            data=run(cmd+[tmp/(tag+side+g[0].name) for side in ['minus','plus'] for g in grid]).splitlines()
            assert len(data)==2*len(grid) and all(line.startswith('PASS') for line in data)
            return [[F(int(x),10**(9 if tag=='A' else 12)) for x in line.split()[-5:]] for line in data]
        tables=dict(zip('AB',pool.map(mean,'AB')))
        report('PASS two independent conditional CDF and charge integrations')
        margin.verify(tables,dest)
        report(run([sys.executable,'-B','boundary.py',dest/'charges_B.csv']))
    (dest/'checks.txt').write_text('\n'.join(checks)+'\n',newline='\n')
if __name__=='__main__':
    try:
        calculate()
        unique.verify()
        print('PASS all finite checks for uniqueness and convergence')
    except Exception as e:
        print('FAIL',repr(e),flush=True)
        raise
