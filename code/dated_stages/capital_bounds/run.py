"""Capital bounds for log utility under TFP changes.
Adapted from Tohid Atashbar, Paper 2, Version 1.2, code/corridor (MIT).
Revised witnesses and CDF tests from a scaled pre-reform law.
"""
from dyn import *
if not __debug__: raise RuntimeError('Enable assertions')
lo,hi=Q('1.04044'),Q('1.04049')
assert (m/((lo-d)*Q('.90')))**25<Q('1.20')**16
assert (m/((hi-d)*Q('1.10')))**25>Q('.87')**16
assert Q('.87')**9>Q('.95')**25
assert Q('.87')**16*Q('1.10')**25>1
assert (m/((lo-d)*Q('.99')))**25<Q('1.033')**16
assert (m/((hi-d)*Q('1.01')))**25>Q('.9996')**16
assert (m/(hi-d))**25>Q('1.0153')**16
assert (m/(lo-d))**25<Q('1.016')**16
assert (m/((lo-d)*Q('.95')))**25<Q('1.101')**16
assert Q('.86')**16*Q('1.10')**25<1
assert Q('.13')*Q('.90')**55<Q('.0004')
assert Q('1.15')/Q('1.0153')<Q('1.133')
assert Q('.9996')/Q('1.016')>Q('.983')
verify_tangent()
verify_cap()
assert R(cap)>1
x=Q('1.22');V=path(x)
row=list(map(Q,(base_dir/'forced142000.txt').read_text().split()))
assert row[-1]==cap
for v in row:
    S=endogenous(V,x)
    assert Q('1.20')<v<=cap and residual(S,v,x)<0
    V=evalC(S,v);x=v
print('PASS cap 1.22 for TFP multiplier in [.90,1.10]')
initial=old_law()
assert attempt(Q('1.22'),Q('1.17'),initial)
assert attempt(Q('1.17'),Q('1.15'),initial)
print('PASS cap 1.15 for TFP multiplier in [.95,1.10] at all dates and [.90,1.10] from t=120')
