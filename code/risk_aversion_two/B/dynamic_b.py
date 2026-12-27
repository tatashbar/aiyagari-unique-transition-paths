"""Exact price enclosures for the independent threshold iteration."""
from fractions import Fraction as Q
from pathlib import Path
import sys, subprocess, tempfile

P=10**12

def root(x,n):
    y=x.numerator*P**n//x.denominator
    l,h=0,2*P
    while h-l>1:
        m=(h+l)//2
        if m**n<=y: l=m
        else: h=m
    assert l**n<=x*P**n<=h**n
    return Q(l,P),Q(h,P)

def constants(f,folder):
    # .038 is below 1-sqrt(beta/min r) at both endpoints.
    rows=[list(map(int,l.split())) for l in (Path(folder)/'band').read_text().splitlines()]
    assert len(rows)==98
    s0,s1,m=rows[0]
    assert 850<=s0<=s1<=1200 and 0<=m<=40000000
    print(s0,s1,m,file=f)
    x=Q('.85')
    duh=Q('.64')/x**2
    assert Q('1.2')*Q(9,16)*Q(25,16)/Q('.8')**3*duh**2/8<Q('.60')
    assert (Q('.96')*Q('.11902'))**2/(4*Q('.99')**3)*duh**2/8<Q('.002')
    for t in range(-1,97):
        L,U=rows[t+1] if t>=0 else (0,0)
        assert -150000000<=L<=U<=200000000
        sl=Q(m,10**9) if 0<=t<64 else Q('.038')
        print(t,(U-L)*1000,file=f)
        for x in (1+Q(L,10**9),1+Q(U,10**9)):
            w0,w1=root(x**9,25)
            l=Q('.92')+Q('.119011022')*w0/x
            h=Q('.92')+Q('.119011024')*w1/x
            assert (1-sl)**2*l>Q('.96')
            g0=root(Q('.96')*l,2)[0]
            g1=root(Q('.96')*h,2)[1]
            assert g0>Q(".99")
            print(w0*P,w1*P,l*P//1,-(-h*P//1),g0*P,g1*P,file=f)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    with tempfile.TemporaryDirectory() as d:
        bin=d+'/verify'
        subprocess.run(['g++','-static','-std=c++17','-O3','-ffp-contract=off',str(Path(__file__).with_suffix('.cpp')),'-o',bin],check=True)
        with open(d+'/prices','w') as f: constants(f,sys.argv[1])
        with open(d+'/prices') as f: subprocess.run([bin,*sys.argv[1:]],stdin=f,check=True)
