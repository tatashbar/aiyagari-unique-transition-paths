"""Independent arithmetic for the finite radial lift and TFP margins.

Inputs are the fee and initial cost ceilings proved by radial_b.py. The
stationary return, consumption and low-bin slack bounds are those verified
there. All printed bounds are outward decimals. No floating point is used.
"""
from fractions import Fraction as Q
if not __debug__:
    raise SystemExit("Enable assertions")

def radical(x,n):
    """Enclose x^(1/n) by exact integer power comparisons."""
    assert x>=0 and n>0
    den=10**55
    lo,hi=0,den
    a,b=x.numerator*den**n,x.denominator
    while hi**n*b<a:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**n*b<=a:
            lo=mid
        else:
            hi=mid
    assert lo**n*b<=a<=hi**n*b
    if hi**n*b==a: lo=hi
    if lo**n*b==a: hi=lo
    return Q(lo,den),Q(hi,den)

def show(name,l,h,places=35):
    assert l<=h and h-l<Q(1,10**places)
    den=10**places
    def fmt(a):
        sign='-' if a<0 else ''
        u,v=divmod(abs(a),den)
        return sign+str(u)+'.'+str(v).zfill(places)
    print(name,'['+fmt(l*den//1)+', '+fmt(-(-h*den//1))+']')

def constants(g,L,H,q,D,theta):
    v=max(D,theta)
    assert v<Q('7e-8')
    # Absolute derivative bounds for w=x^.36, r=.92+(R-.92)x^(-.64)
    # and their logs. Majorize negative powers by integer powers on x<1.
    x=1-v
    w1=Q('.36')/x
    r1=Q('.64')*(H-Q('.92'))/x**2
    w2=Q('.36')*Q('.64')/x**2
    r2=Q('1.64')*Q('.64')*(H-Q('.92'))/x**3
    eps=Q('1e-8')
    assert r1*v<eps and H+eps<Q('1.04')
    assert max(w2,r2)*v/2<Q('1e-7')
    assert eps/L<Q('1e-7')
    assert Q('.36')/x<Q('.361') and r1/(g*(L-eps))<Q('.04')
    # Opposite signs in the cash change allow max, not a sum.
    assert max(110*r1,Q('1.2')*w1)<Q('8.8')
    beta=Q('.96')
    # In the contraction bound the same stationary R determines both
    # extrema. The derivative has the sign of R-(2g-1)eps.
    assert L>(2*g-1)*eps
    assert (H+eps)**g*beta<q**g*(H-eps)**(g-1)
    assert beta<Q('.964')**g*(L-eps)**(g-1)
    assert q<1
    # E_t <= a|v_t|+b(d|v_{t+1}|+E_{t+1}). Its kernel has first
    # coefficient a, and (a+d)b^j for each j>=1.
    a,b,d=map(Q,('.361','.964','.04'))
    assert (a+b*d)/(1-b)<Q('11.14')
    assert a*a+(a+d)**2*b*b/(1-b*b)<Q('1.52')**2
    E=Q('1.52')*radical(D*D+theta*theta,2)[1]
    assert 0<E<1 and 6/(1-E)<Q('6.001')   # exp(E)-1 <= E/(1-E)
    assert Q('8.8')+Q('6.001')*Q('11.14')<76
    # Relative marginal utility secant is the average of (u/c)^(-j),
    # j=1,...,g. It decreases in u/c. Test both extreme ratios.
    cmin,dy=Q('.79'),Q('.0001')
    z=dy/cmin
    tol=Q('.001') if g==2 else Q('.0005')
    for r in (1-z,1+z):
        assert abs(sum(r**(-j) for j in range(1,g+1))/g-1)<tol
    # A stationary strict low bin is also binding on the trial.
    assert Q('.998')*(1+eps/L)*((1+z)/(1-z))**g<1
    # The successor moment ratio without k is at most 1.5, using the
    # high/low consumption ratio. beta*L<1 and 1+1/g<=2.
    assert beta*L<1 and Q('1.2')/Q('.8')==Q('1.5')
    P=H**2*Q('1.5')/4/(beta*L)**2
    # 1-rho^(1+1/g) <= (1+1/g)(1-rho). At zero stationary
    # saving the released Euler slack pays for this entire loss.
    assert (g+1)*P*dy<cmin
    assert beta*Q('.64')*Q('.5625')==Q('.3456')
    print('assumptions checked for gamma',g)

def test(g,*args):
    L,H,q,fee,init=map(Q,args)
    surplus=Q('.3456')-fee
    t2=surplus/init
    assert 0<t2<1
    tl,th=radical(t2,2)
    ul,uh=radical((1+t2)/(1-q*q),2)
    vl,vh=radical(1+t2,2)
    def cost(t,u,v):
        return Q('1.04')*(110*t+76*u)+Q('6.001')*Q('1.52')*v
    dl,dh=Q('.0001')/cost(th,uh,vh),Q('.0001')/cost(tl,ul,vl)
    sl,sh=dl*tl,dh*th
    constants(g,L,H,q,dh,sh)
    show('theta/D',tl,th)
    show('D',dl,dh)
    show('theta',sl,sh)
    show('A lower',radical((1+sh)**-16,25)[0],radical((1+sl)**-16,25)[1])
    show('A upper',radical((1-sl)**-16,25)[0],radical((1-sh)**-16,25)[1])
    for key in ('.90','.95','.99','.999999999','1','1.000000001','1.01','1.05','1.1'):
        A=Q(key)
        l,h=radical(A**-25,16)
        lo=surplus*dl**2-init*max((h-1)**2,(l-1)**2)
        hi=surplus*dh**2-init*(0 if l<=1<=h else min((h-1)**2,(l-1)**2))
        assert lo>0 if abs(A-1)<=Q('1e-9') else hi<0
        show('margin A='+key,lo,hi,40)

if __name__=='__main__':
    test(2,'1.03900','1.03902','.998739','.24688180','13.88148673')
    test(3,'1.03733','1.03736','.998640','.30142839','20.34032090')
