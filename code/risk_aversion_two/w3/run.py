"""Static verification of 900-date paths."""
from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
import tempfile
if not __debug__:raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
root=here.parent
if (root/'proof/aim3/bridge_b.cpp').exists():root=root/'proof'
trial=here/'example.txt'
scales=('1.05','.95','1.10','.90')
data=trial.read_text().splitlines()
assert len(data)==len(scales)
for index,row in enumerate(data):
    A=Q(scales[index])
    v=list(map(int,row.split()))
    assert len(v)==900 and max(map(abs,v))<=200000000000
    l=1+Q(v[0]-1,10**12)
    h=1+Q(v[0]+1,10**12)
    assert l**16<A**-25<h**16
    print('input',index,'TFP multiplier',A,flush=True)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp).resolve()/'centers'
    subprocess.run(['g++','-O3','-std=c++17','-I',root/'vnew1','-I',root/'aim3',
                    '-pthread','-ffp-contract=off','-fopenmp-simd','-static',
                    here/'fast.cpp',root/'aim3/bridge_b.cpp','-o',exe],check=True)
    subprocess.run([exe,trial,*sys.argv[1:]],cwd=root/'vnew1',check=True)
