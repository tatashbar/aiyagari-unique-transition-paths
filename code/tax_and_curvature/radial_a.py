"""Verify growing-weight certificates at h=beta.
Uses interval arithmetic and stationary comparators of Paper 2.
No floating point in proof decisions.
"""
from pathlib import Path
import sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'paper2_inputs'/'benchmark'))
from local import I,N,num,one,two,four,powi,root,units
from law import law
from tails import tails,D
from bounds import rates
if not __debug__ or len(sys.argv)!=1: raise SystemExit('Run as python3 -B code/tax_and_curvature/radial_a.py')
stored={}
def run(g,m0,a,d,f,sign):
    w=I(N+sign*N//(1000 if g==2 else 2000))
    eps=N//(10**7); rad=I(-eps,eps)
    print('endpoint',w.l)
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
    r=R+rad
    step=N//100
    k=[tuple(int(y)*100 for y in line.split()) for line in (base/f'g{g}k.txt').read_text().splitlines()]
    assert len(k)*step==B and all(len(z)==2 and min(z)>0 and max(z)<=N//4 for z in k)
    h=num(960);e=num(640)*(R-num(920));m=num(m0)
    factor=I(R.l)/(h*root(h*I(R.l),g))
    worst=gap=N**2
    costs=[[],[]];initial=[[],[]];fail=[]
    for i in (0,1):
        p=num(900-800*i)
        for j,row in enumerate(k):
            b=I(j*step,(j+1)*step)
            c,dev,_=state(i,b)
            assert c.h<6*N and c.l>79*N//100
            H=powi(one+m*b,g)
            U=powi(one+m*dev/(one+m*b),g)
            M=(num(360)+rad)*num(800+400*i)-(e+rad)*b
            T=h*c*(e*(one-powi(c,g)/H)+rad)/num(1000*g)
            if i==0 and j==0:
                ls,hs=[state(t,I(0))[0] for t in (0,1)]
                assert (h*R*powi(c,g)*(p/powi(ls,g)+(one-p)/powi(hs,g))).h<998*N//1000
                C=r.sq()*h*w-R.sq()*I(row[i])
                E=T+h*r*w*M
                cost=I(0)
            else:
                s=I(max(0,b.l+state(i,I(b.l))[1].l),min(B,b.h+state(i,I(b.h))[1].h))
                pair=k[min(len(k)-1,s.l//step):s.h//step+1]
                kl,kh=[I(min(z[t] for z in pair)) for t in (0,1)]
                l=state(1,s)[0]/state(0,s)[0]
                def clip(x):return max(l.l,min(x,l.h))
                ll=I(clip((kh/kl).l),clip((kh/kl).h))
                denom=one-p+p*powi(ll,g)
                P=I((factor*(p*powi(ll,g+1)*kl+(one-p)*kh)/(denom*root(denom,g))).l)
                C=R.sq()*((one+rad).sq()*w*(h*P/(w+P)-w*(U-h).sq()/(four*U*(w+P)))-I(row[i]))
                E=T+r*w*M*(h*(w+two*P)-U*w)/(two*(w+P))
                cost=U*w.sq()*M.sq()/(four*(w+P))
            assert C.l>0,(g,i,j,C.l)
            val=H*num(1000*g)*(cost+E.sq()/(four*C))/powi(c,g+1)
            cap=num(a)+num(d)*I(b.l)+num(f)*I(max(0,b.l-16*N)).sq()
            if g==3 and i==j==0: cap=cap+num(30)
            costs[i].append(val.h)
            cash=num(920)*b+(num(360)+rad)*((R-num(920))*b+num(800+400*i))
            start=H*U*num(1000*g)*num(1001)*cash.sq()/(four*powi(c,g+1))
            initial[i].append(start.h)
            if cap.l<=val.h: fail.append((i,j,cap.l-val.h))
            worst=min(worst,C.l);gap=min(gap,cap.l-val.h)
    print('curvature',g,'bins',2*len(k),'minimum pivot and unused charge in 1e-14 units',worst,gap,flush=True)
    assert not fail,(len(fail),fail[:3],fail[-3:])
    if sign<0:
        stored[g]=costs
        return
    costs=[[max(x,y) for x,y in zip(a,b)] for a,b in zip(costs,stored[g])]
    if g==2:
        A,W,_=tails(2,1,1,4)
        L,Y,_=tails(2,0,0,4)
        us=ls=F(1,4)
    else:
        A,W=law(g,1)
        L,Y=law(g,0)
        us=1+F(3*(rates[g][1]-rates[g][0]),100000)
        ls=1/us
    def bound(t):
        total=0
        for i in (0,1):
            j=p=0
            for x,q in zip(L,Y[i]):
                while q:
                    while not p:
                        p=W[i][j];j+=1
                    left=min(len(k)-1,int(ls*x//step))
                    right=min(len(k)-1,int(us*A[j-1]//step))
                    assert left<=right
                    n=min(p,q);p-=n;q-=n
                    total+=n*max(t[i][left:right+1])
        return F(total,D*N)
    assert bound(costs) <= F(".24688180" if g==2 else ".30142839")
    assert bound(initial) <= F("13.88148673" if g==2 else "20.34032090")
    print('cost and initial cost ceilings in 1e-8 units',*[-(-bound(t)*10**8//1) for t in (costs,initial)],flush=True)
for sign in (-1,1):
    run(2,42,180,27,100,sign)
    run(3,40,190,29,50,sign)
