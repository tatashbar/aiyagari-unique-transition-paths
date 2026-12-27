"""Optional numerical proposal. Run from the top folder of the repository.
The floating point margins guide a search for storage multipliers.
The certificate programs read only the integer witness in code/.
"""
import numpy as np
b=np.arange(14000)*.01;d=b+.01
R=1.04044;T=1.04049;h=.96;e=.64*(R-.92);m=.042;tau=.95
A,*u=np.loadtxt('code/paper2_inputs/annual/R104044.txt').T
B,*v=np.loadtxt('code/paper2_inputs/annual/R104049.txt').T
def bounds(x):
 l=[];r=[];cl=[];ch=[]
 for i in range(2):
  a=R*x+.8+.4*i-np.interp(x,A,u[i+2])
  z=T*x+.8+.4*i-np.interp(x,B,v[i])
  l.append(a);r.append(z)
  cl.append(T*x+.8+.4*i-z-.00005*x)
  ch.append(R*x+.8+.4*i-a+.00005*x)
 return list(map(np.array,[l,r,cl,ch]))
a,_,c,_=bounds(b)
_,z,_,D= bounds(d)
_,_,l,_=bounds(np.maximum(0,a))
_,_,_,r=bounds(np.minimum(140,z))
lo=np.maximum(1,l[1]/r[0]-.0001);hi=r[1]/l[0]+.0001
j=np.maximum(0,np.floor(a*100-.000001).astype(int))
k=np.minimum(13999,np.floor(z*100+.000001).astype(int))
L=1+m*(bounds(d)[0]-d)/(1+m*b)
U=1+m*(bounds(b)[1]-b)/(1+m*d)
L=np.minimum(L,1+m*(bounds(d)[0]-d)/(1+m*d))
U=np.maximum(U,1+m*(bounds(b)[1]-b)/(1+m*b))
H=1+m*b
M=(.288+np.array([[0],[.144]]))-e*b
p=np.array([[.9],[.1]])
cost=.178+.0249*b+np.where(b>=39.8,9500,0)
def minimize(kl,kh):
 f=np.clip(kh/kl,lo,hi)
 return (p*f*f*kl+(1-p)*kh)/(h*h*(1+p*(f-1))**2)
def calc(K):
 kl=K[0,k];kh=K[1,k]
 for i in range(1,(k-j).max()+1):
  idx=np.maximum(j,k-i)
  kl=np.minimum(kl,K[0,idx]);kh=np.minimum(kh,K[1,idx])
 P=minimize(kl,kh)
 V=h*P/(1+P)-(h-U)**2/(4*L*(1+P))
 E=h*e*c*(1-tau*c/H)+R*M*(h*(1+2*P)-U)/(2*(1+P))
 F=U*(np.abs(M)+.002)**2/(4*(1+P))
 margin=cost*c*c/(H+.00042)-F
 req=(np.abs(E)+.0004+np.abs(M)*.0001)**2/(4*margin*R**2)
 K1=V-req-1e-6
 K1[0,0]=.25
 return K1
if __name__=='__main__':
 print('max width',np.max(k-j),a[0,0])
 K=np.ones_like(a)*.055
 for i in range(2001):
  N=calc(K)
  if i%200==0:print(i,N.min(),np.max(np.abs(N-K)),np.unravel_index(N.argmin(),K.shape))
  if N.min()<=0:break
  K=N
 np.savetxt('proposed_onek.txt',np.rint(K.T*1e12).astype('int64'),fmt='%d')
