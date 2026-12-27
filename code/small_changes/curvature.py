"""Verify growing-weight certificates at h=beta.
Uses interval arithmetic and stationary comparators of Paper 2.
No floating point in proof decisions.
"""
from pathlib import Path
import sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'paper2_inputs/benchmark'))
from local import I,N,num,one,two,four,powi,root,units
from law import law
from tails import tails,D
from bounds import rates
if not __debug__ or len(sys.argv)!=1: raise SystemExit('Run as python3 -B code/small_changes/curvature.py')
def run(g,m0,a,d,f):
    B,R,state=units(g)
    if g==2:
        from energy import brackets,interp
        def state(i,b):
            def delta(x,j):
                rate=rates[g][j]-100000
                return ((rate*x+j*99999)//100000+(4+2*i)*N//5
                        -interp(brackets[j][0],brackets[j][3+i-2*j],x,not j))
            y=num(800+400*i)
            c=I(((R-one)*I(b.l)+y).l-delta(b.l,1),((R-one)*I(b.h)+y).h-delta(b.h,0))
            return c,I(delta(b.h,0),delta(b.l,1)),None
    step=N//100
    k=[tuple(int(y)*100 for y in line.split()) for line in (base/f'g{g}k.txt').read_text().splitlines()]
    assert len(k)*step==B and all(len(z)==2 and min(z)>0 for z in k)
    h=num(960);e=num(640)*(R-num(920));m=num(m0)
    factor=I(R.l)/(h*root(h*I(R.l),g))
    worst=gap=N**2
    fail=[]
    for i in (0,1):
        p=num(900-800*i)
        for j,row in enumerate(k):
            b=I(j*step,(j+1)*step)
            c,dev,_=state(i,b)
            H=powi(one+m*b,g)
            U=powi(one+m*dev/(one+m*b),g)
            M=num(360)*num(800+400*i)-e*b
            T=h*e*c*(one-powi(c,g)/H)/num(1000*g)
            if i==0 and j==0:
                ls,hs=[state(t,I(0))[0] for t in (0,1)]
                assert (h*R*powi(c,g)*(p/powi(ls,g)+(one-p)/powi(hs,g))).h<N
                C=R.sq()*(h-I(row[i]))
                E=T+h*R*M
                cost=I(0)
            else:
                s=I(max(0,b.l+state(i,I(b.l))[1].l),min(B,b.h+state(i,I(b.h))[1].h))
                pair=k[min(len(k)-1,s.l//step):s.h//step+1]
                kl,kh=[I(min(z[t] for z in pair)) for t in (0,1)]
                l=state(1,s)[0]/state(0,s)[0]
                def clip(x):return max(l.l,min(x,l.h))
                ll=I(clip((kh/kl).l),clip((kh/kl).h))
                w=one-p+p*powi(ll,g)
                P=I((factor*(p*powi(ll,g+1)*kl+(one-p)*kh)/(w*root(w,g))).l)
                C=R.sq()*(h*P/(one+P)-(U-h).sq()/(four*U*(one+P))-I(row[i]))
                E=T+R*M*(h*(one+two*P)-U)/(two*(one+P))
                cost=U*M.sq()/(four*(one+P))
            assert C.l>0,(g,i,j,C.l)
            val=H*num(1000*g)*(cost+E.sq()/(four*C))/powi(c,g+1)
            cap=num(a)+num(d)*I(b.l)+num(f)*I(max(0,b.l-16*N)).sq()
            if g==3 and i==j==0: cap=cap+num(30)
            if cap.l<=val.h: fail.append((i,j,cap.l-val.h))
            worst=min(worst,C.l);gap=min(gap,cap.l-val.h)
    print('curvature',g,'bins',2*len(k),'minimum pivot and unused charge in 1e-14 units',worst,gap,flush=True)
    assert not fail,(len(fail),fail[:3],fail[-3:])
    extra=0
    if g==2:
        A,W,_=tails(2,1,1,4)
        r=F(1,4)
    else:
        A,W=law(g,1)
        r=1+F(3*(rates[g][1]-rates[g][0]),100000)
        x,v=law(g,0)
        low=F(sum(w for u,w in zip(x,v[0]) if u<r*step),D)
        print('upper mass, low bin',low)
        assert low<F('.05')
        extra=F('.03')*low
    second=F(sum(max(0,-(-x*r.numerator//r.denominator)-16*N)**2*(u+v) for x,u,v in zip(A,*W)),D*N**2)
    upper=(a+d*F(9,16)/(F(R.l,N)-F('.92'))+f*second)/1000+extra
    print('expected cost upper bound in 1e-8 units',-(-upper*10**8//1),'gain .3456',flush=True)
    assert upper<F('.3456')
run(2,42,180,27,100)
run(3,40,190,29,50)
