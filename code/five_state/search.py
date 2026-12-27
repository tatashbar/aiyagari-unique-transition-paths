"""Exploratory proposal replay. Floating-point scores and roots are not proof.
Runs independently of the verifiers.
"""
from math import log

def score(beta,gamma,alpha,delta):
    return max(max(0,lo-x,x-hi)/(hi-lo) for x,(lo,hi) in
               zip((beta,gamma,alpha,delta),[(.94,.99),(1,5),(.25,.4),(.04,.12)]))

def change(g,b,a1,a2,f):
    r=g*g/b
    a3=f*b*g
    s=a3+a1+a2
    def sign(d):
        # Paper 2, Section 9, alternating perturbation.
        a=(r-d)*s/(1+g+g*g+g**3+.375+(1-d)*s)
        den=(r+g)*(r*r+g*g)
        L=1-r-g+r*r+r*g+g*g
        J=r*(1+a)-(1-a)*d
        e=(1-a)*(1-d/r)/2
        b1=1+a+(r-1)*J-J*r*r*L/den
        b2=1+a-J+J*r*L/den
        b3=1+a-J*L/den
        return (2*a+e)*g*(1+g*g)/(r+g)+b1*a1+b2*a2+b3*a3
    if sign(0)>=0 or sign(r)<=0:return 0.
    lo,hi=0.,r
    for _ in range(52):
        mid=(lo+hi)/2
        if sign(mid)<0:lo=mid
        else:hi=mid
    return (lo+hi)/2

print('Computed only. Alternating-sign cutoff in d, maximized over g=.030,...,.349.')
for b in [.96,.70,.50,.41]:
    for u in [.01,.04,.08]:
        d,g=max((change(j/1000,b,u,u/3,.995),j/1000) for j in range(30,350))
        print('beta %.2f a1 %.2f a2 a1/3 g %.3f d %.9f'%(b,u,g,d))
print('Selected separate trial beta .42 a1 .01 a2 .004 g .147 cutoff %.9f trial .028137'
      %change(.147,.42,.01,.004,.995))
for name,b,g,a,d in [('Paper 2',.96,2,2275701/721672576,.001),
                      ('new five',.42,2,.001085449022797,.028137)]:
    T=log(b)/log(.96)
    print('%s D %.7f discount-implied T %.4f retained %.7f vs required %.7f'
          %(name,score(b,g,a,1-d),T,.92**T,d))
