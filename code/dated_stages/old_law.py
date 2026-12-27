"""Compare each synthetic predecessor law directly with the scaled taxed law."""
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'capital_bounds'))
from dyn import *
def taxed(t):
    R=Q('1.039')
    u=1-Q(t,100)
    income=Q(t,100)*Q('.5625')*(R-1)/(Q('.08')*u+R-1)
    limit=m/(Q('.08')+(1/beta-1)/u)
    assert limit**25>Q('.87')**16
    assert (m/(Q('.08')+(R-1)/u))**25<Q('1.101')**16
    assert Q('.87')**9>Q('.94')**25
    table=[tuple(Q(int(z),10**10) for z in row.split()) for row in (base/'old_tax'/('t%d.txt'%t)).read_text().splitlines()]
    steps=[]
    for i in range(2):
        lower=[]
        for x in A:
            a=Q(x,P)
            k=bisect.bisect_right(table,(a,1000))-1
            p,q=table[k:k+2]
            c=p[3+i]+(q[3+i]-p[3+i])*(a-p[0])/(q[0]-p[0])
            lower.append(max(0,min(M,int(2500*(R*a+ell[i]+income-c)))))
        steps.append(lower)
    v=[{0:1},{0:1}]
    for _ in range(60):
        out=[{},{}]
        for i,f in enumerate(v):
            for j,count in f.items():
                k=steps[i][j]
                for l,w in enumerate(out): w[k]=w.get(k,0)+(9 if l==i else 1)*count
        v=out
    return [sorted(d.items()) for d in v]
def verify(law,init):
    for i,f in enumerate(law):
        a=b=j=0
        ref=init[i]
        for k,mass in sorted(f.items()):
            if not mass: continue
            while j<len(ref) and 94*ref[j][0]<100*k:
                b+=ref[j][1];j+=1
            assert a*2*10**60>=b*DEN,(i,k,a*2/DEN,b/10**60)
            a+=mass
        assert a==DEN//2
if __name__=='__main__':
    inputs=[taxed(t) for t in (10,20)]
    for Z,U in ((Q('1.22'),Q('1.17')),(Q('1.17'),Q('1.15'))):
        B=[U]+[Q(1)]*N
        C=superc(Z)
        for row in (base_dir/('forced%d.txt'%int(Z*100000))).read_text().splitlines():
            W=laws(C,B)
            for F in W.values():
                for ref in inputs:verify(F,ref)
            for i,x in enumerate(map(Q,row.split()),1):B[i]=max(x,B[i])
        print('PASS tax CDF',Z)
