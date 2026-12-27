"""Run the primary verifier using a freshly certified stationary comparison."""
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
here=Path(__file__).resolve().parent
m=here/'mesh.txt'
e=here/'example.txt'
dest=Path(sys.argv[1] if len(sys.argv)>1 else here/'results').resolve()
dest.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    for exe in ('stage','fast'):
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-static',
                        here/(exe+'.cpp'),'-o',tmp/exe],check=True)
    with (dest/'stationA.txt').open('wb') as f:
        subprocess.run([tmp/'stage'],cwd=tmp,stderr=subprocess.STDOUT,stdout=f,check=True)
    def part(file,lo,hi,direct):
        grids=(11800,13500) if direct else (7300,8500)
        x=subprocess.check_output([tmp/'fast',file,*map(str,(lo,hi,int(direct),*grids))],cwd=tmp)
        rows=[row.split() for row in x.splitlines()]
        assert len(rows)==hi-lo+1
        for i,row in enumerate(rows,lo):
            assert len(row)==9 and int(row[0])==i and 0<float(row[-1])<(.0001 if direct else .00023)
        return x
    (dest/'directA.txt').write_bytes(part(e,1,4,True))
    for file,size,label in [(m,993,'centerA.txt'),(here/'mid.txt',992,'midA.txt')]:
        count=sum(1 for row in file.read_text().splitlines())
        assert count==size
        span=(count+3)//4
        def batch(lo):
            return part(file,lo,min(count,lo+span-1),False)
        with ThreadPoolExecutor(4) as pool:
            (dest/label).write_bytes(b''.join(pool.map(batch,range(1,count+1,span))))
