"""Independent 900-date mesh residual check with a shared stationary solve.

Provide the mesh filename and optionally a thread count and zero-based rows.
Without a row list all 993 primary centers or 992 halfway centers are checked.
"""
from pathlib import Path
import subprocess
import sys
import tempfile
if not __debug__:
    raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
root=here.parent
if (root/'proof/aim3/bridge_b.cpp').exists():
    root=root/'proof'
trial=Path(sys.argv[1]).resolve()
with trial.open() as data:
    count=sum(1 for _ in data)
    assert count in (992,993)
    data.seek(0)
    for j in range(count):
        xs=list(map(int,data.readline().split()))
        assert len(xs)==900 and xs[0]==-138400000000+320000000*j+160000000*(993-count)
        assert max(map(abs,xs))<=200000000000
    assert not data.read().strip()
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp).resolve()/'mesh'
    subprocess.run(['g++','-O3','-std=c++17','-I',root/'vnew1','-I',root/'aim3',
                    '-pthread','-ffp-contract=off','-fopenmp-simd','-static',
                    here/'mesh_b.cpp',root/'aim3/bridge_b.cpp','-o',exe],check=True)
    subprocess.run([exe,trial,*sys.argv[2:]],cwd=root/'vnew1',check=True)
