"""Exact initial derivative bound. Run python3 -B price.py directory-of-d0-and-q-minus-one."""
from pathlib import Path
from sys import argv
from bisect import bisect_right
if not __debug__:
    raise SystemExit("Please enable assertions")
path = Path(argv[1])
D = 10**9
P = 10**17

def read(name, n, step):
    low = [[], []]
    high = [[], []]
    with (path/name).open() as f:
        for j,line in enumerate(f):
            x,l,h,L,H=map(int,line.split())
            assert x == j*step and 0<=l<=L and 0<=h<=H
            low[0].append(l)
            low[1].append(h)
            high[0].append(L)
            high[1].append(H)
    assert len(low[0])==n
    return low,high

d=read("d0.txt",32001,5_000_000)[0]
q=read("q-1.txt",16001,10_000_000)[1]
smin,smax,slope=map(int,(path/"band").read_text().splitlines()[0].split())
def wage(v):
    w=int(D*(v/1000)**.36)
    while (w+1)**25*1000**9<=v**9*D**25:w+=1
    while w**25*1000**9>v**9*D**25:w-=1
    return w
def ceiling(x,y):
    return (x+y-1)//y

def cost(i,l,h):
    wl,wh=wage(l),wage(h)+1
    v=ceiling((wl+1)*1000,l)
    # Cash chord lower bound, in billionths. The knot at zero saving has
    # positive cash and is joined to the origin. Last chord extends at the specified slope.
    knots=[a*5_000_000+z for a,z in enumerate(d[i])]
    assert all(a<b for a,b in zip(knots,knots[1:]))
    assert q[i][0]==P//2 and q[i][-1]==0
    ell=(800+400*i)*1_000_000
    worst=0
    total=0
    for j in range(len(q[i])-1):
        p=q[i][j]-q[i][j+1]
        assert p>=0
        if q[i][j]==0:continue
        # Cover even the full interval [j/100, (j+1)/100]. This only
        # needs weak-tail inequalities on the grid, not atomic support.
        a,b=j*10_000_000,(j+1)*10_000_000
        lo=920*l*a//10**6+wl*(117347650*a//D+ell)//D
        top=ceiling(117347710*b,D)+ell
        hi=ceiling(920*h*b,10**6)+ceiling(wh*top,D)
        A=ceiling(920*b,1000)+ceiling(36*v*top,100*D)
        k=bisect_right(knots,lo)-1
        if k<0:
            c=lo
        elif k==len(knots)-1:
            c=d[i][k]+slope*(lo-knots[k])//D
        else:
            c=d[i][k]+(lo-knots[k])*(d[i][k+1]-d[i][k])//(knots[k+1]-knots[k])
        assert 0<c<=hi
        ht=D+ceiling(41*(hi-c),1000)
        fee=ceiling(3*ht**3*A**2,4*c**4)
        worst=max(worst,fee)
        total+=worst*p
    return total

def show(v):
    return str(v//D)+"."+str(v%D).zfill(9)
B=0
for l in range(smin,smax,10):
    h=min(l+10,smax)
    val=ceiling(sum(cost(i,l,h) for i in range(2)),P)
    print("Scale",l,h,"bound",show(val))
    B=max(B,val)
print("Initial B <=",show(B))
worst=0
for t in (0,4,8,16,32,64,96):
    L,U=read("q%d.txt"%t,16001,10_000_000)
    inc=dec=0
    for i in (0,1):
        assert L[i][-1]==U[i][-1]==0 and L[i][0]==U[i][0]==P//2
        for j in range(16000):
            b=(j+1)*10_000_000
            up=U[i][j]-U[i][j+1]
            low=L[i][j]-L[i][j+1]
            assert min(up,low)>=0
            inc+=up*(140000000+ceiling(16*b,1000)+ceiling(75*max(0,b-16*D)**2+6*max(0,b-10*D)**2,1000*D))
            dec+=low*max(0,150-j)
    a=ceiling(inc,P)
    b=ceiling(dec*14*D,150*100*P)
    worst=max(worst,a+b)
    print("epoch",t,"E mu <=",show(a+b),"increasing",show(a),"decreasing",show(b))
print("Worst charge <=",show(worst))
assert B<22*D and worst<285000000
