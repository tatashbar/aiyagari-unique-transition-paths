"""Checks for the uniqueness theorem only. Called by run.py, or run python3 -B unique.py. No packages required."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run, PIPE
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import os,sys,csv
if not __debug__:raise SystemExit("FAIL assertions are disabled")
root=Path(__file__).resolve().parent
os.chdir(root)
sys.path.insert(0,str(root))
import domain
def task(cmd,**kw):
    return run(cmd,check=True,text=True,stdout=PIPE,**kw).stdout
def verify():
    with TemporaryDirectory(dir=root) as tmp, ThreadPoolExecutor(4) as pool:
        d=Path(tmp)
        corridor=pool.submit(task,[sys.executable,'-B','-u','corridor.py'])
        def compile_one(name):
            task(['g++','-static','-O3','-ftrapv','-std=c++20',f'{name}.cpp','-o',d/name])
        list(pool.map(compile_one,('residual','verify','verify_b','check_claims')))
        print('PASS compiled four exact arithmetic programs',flush=True)
        table=d/'claims'
        with table.open('w') as out, open('budget.txt') as txt:
            n=domain.write(out,txt,d/'residual')
        print('PASS price coverage and consumption enclosures for',n,'claims',flush=True)
        with table.open() as inp:
            first=pool.submit(task,[d/'verify'],stdin=inp)
            second=pool.submit(task,[d/'verify_b',table])
            third=pool.submit(task,[d/'check_claims',table])
            a,b=first.result(),second.result()
            print(third.result(),end='',flush=True)
        print(a,b,sep='',flush=True)
        assert f'{n} claims,' in a and f'{n} cost inequalities' in b
        rows=[l.split() for l in a.splitlines()[2:-1]]
        assert rows==[l.split()[1:] for l in b.splitlines()[:-1]]
        assert len(rows)==13 and all(min(int(y),int(z))>0 for x,y,z in rows)
        # Recompute the unit clearing term, total cost and the unnormalized gap.
        data=[tuple(map(int,line.split())) for line in open('budget.txt')]
        output=[]
        for label,norm,raw in rows:
            lo,hi=map(F,label.split('/') if label!='overall' else ['0','2'])
            low=min(F('.984'),F('.9')*lo+F('.0984'))
            high=max(F('1.221'),F('.92')*hi+F('.097614'))
            cells=[]
            for i,I,j,J,t,m,h0,h1 in data:
                if min(I,J)<low*1000 or max(i,j)>high*1000:continue
                gap=1-F(h0+h1,2000000)-F(468*I*m,10**11)
                cells.append((gap,gap*F(9*t,40000)))
            assert int(norm)==int(10**8*min(u for u,v in cells))
            assert int(raw)==int(10**8*min(v for u,v in cells))
            def decimal(n):return f'{n//10**8}.{n%10**8:08}'
            output.append([label,'1',decimal(10**8-int(norm)),'0',decimal(int(norm)),decimal(int(raw))])
        print('PASS two independent energy checks agree on every margin',flush=True)
        c=corridor.result()
        print(c,end='',flush=True)
        assert c.count('PASS')==5
        dest=root.parents[1]/'outputs'/'scaled'
        dest.mkdir(parents=True,exist_ok=True)
        for path,s in [('corridor.txt',c),('energy_A.txt',a),('energy_B.txt',b)]:
            (dest/path).write_text(s,newline='\n')
        with (dest/'margins.csv').open('w',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(['s_range','clearing_unit','cost_upper','extra_tail','relative_margin_lower','raw_margin_lower'])
            w.writerows(output)
        print('PASS all finite claims')
if __name__=='__main__':
    try:verify()
    except Exception as e:
        print('FAIL',repr(e),flush=True)
        raise
