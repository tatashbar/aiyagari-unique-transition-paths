"""Optional numerical proposal. Run from the top folder of the repository.
The floating point margins guide a search for storage multipliers.
The certificate programs read only the integer witness in code/.
"""
import numpy as np,sys
g=int(sys.argv[1])
if g not in (2,3):raise SystemExit("Use curvature 2 or 3")
m=.042 if g==2 else .040
tau=1.;h=.96
top=(110,100)[g-2];b=np.arange(100*top)*.01;d=b+.01
L,T=[(103900,103902),(103733,103736)][g-2]
path='code/paper2_inputs/benchmark/'
A,*u=np.loadtxt(path+f'R{g}_{L}.txt').T/1e14
B,*v=np.loadtxt(path+f'R{g}_{T}.txt').T/1e14
R=L/1e5;T=T/1e5;e=.64*(R-.92)
r=1+3*(T-R) if g>2 else 1
def bounds(x):
 l=[];t=[];cl=[];ch=[]
 for i in range(2):
  y=.8+.4*i
  a=(R-1)*np.minimum(top,r*x)+y-np.interp(r*x,A,u[i+2])
  z=(T-1)*x/r+y-np.interp(x/r,B,v[i])
  a=np.minimum(a,a/r);z=np.maximum(z,z*r)
  l.append(x+a);t.append(x+z)
  cl.append((R-1)*x+y-z)
  ch.append((T-1)*x+y-a)
 return list(map(np.array,[l,t,cl,ch]))
a,t,c,_=bounds(b);u0,z,_,D=bounds(d)
_,_,l,_=bounds(np.maximum(0,a));_,_,_,rr=bounds(np.minimum(top,z))
lo=np.maximum(1,l[1]/rr[0]-.00001);hi=rr[1]/l[0]+.00001
j=np.maximum(0,np.floor(a*100-.000001).astype(int))
k=np.minimum(len(b)-1,np.floor(z*100+.000001).astype(int))
L=(1+m*np.minimum((u0-d)/(1+m*b),(u0-d)/(1+m*d)))**g
U=(1+m*np.maximum((t-b)/(1+m*b),(t-b)/(1+m*d)))**g
H=(1+m*b)**g;H1=(1+m*d)**g
M=(.288+np.array([[0],[.144]]))-e*b
p=np.array([[.9],[.1]])
cost=.18+.027*b+.1*np.maximum(0,b-16)**2
if g==3:
 cost=.19+.029*b+.05*np.maximum(0,b-16)**2
def calc(K):
 kl=K[0,k];kh=K[1,k]
 for i in range(1,(k-j).max()+1):
  idx=np.maximum(j,k-i)
  kl=np.minimum(kl,K[0,idx]);kh=np.minimum(kh,K[1,idx])
 f=np.clip(kh/kl,lo,hi)
 P=R**(1-1/g)/h**(1+1/g)*(p*f**(g+1)*kl+(1-p)*kh)/(1-p+p*f**g)**(1+1/g)
 V=h*P/(1+P)-(h-U)**2/(4*L*(1+P))
 E=h*e*c*(1-tau*c**g/H)/g+R*M*(h*(1+2*P)-U)/(2*(1+P))
 F=U*(np.abs(M)+.002)**2/(4*(1+P))
 margin=cost*c**(g+1)/(g*H1)-F
 req=(np.abs(E)+.00028+np.abs(M)*.00016)**2/(4*margin*R**2)
 K1=V-req-1e-6
 if g==3:
  req=(np.abs(E)+.00014+np.abs(M)*.00009)**2/(4*margin*R**2)
  K1=V-req-3e-7
 K1[0,0]=.25
 return K1
if __name__=='__main__':
 print('max width',np.max(k-j),a[0,0],flush=True)
 K=np.ones_like(a)*.055
 for i in range(2001):
  N=calc(K)
  if i%200==0:print(i,N.min(),np.max(np.abs(N-K)),np.unravel_index(N.argmin(),K.shape),flush=True)
  if N.min()<=0:print('failed',i,np.unravel_index(N.argmin(),K.shape));break
  K=N
 np.savetxt(f'proposed_g{g}k.txt',np.rint(K.T*1e12).astype('int64'),fmt='%d')
