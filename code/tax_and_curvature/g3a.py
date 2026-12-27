"""Proof of the global quadratic bound at curvature three. Run beside local.py.
Requires Python 3 and GNU g++ with checked signed integer arithmetic.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'paper2_inputs'/'benchmark'))
from local import units,root,num,powi,I,N,one
from fractions import Fraction as Fr
from energy import price
def expand(x,eps=N//10000):
 return I(x.l-eps,x.h+eps)
def mov(b,c,ds):
 return I(max(0,b.l-N//10000),b.h+N//10000),expand(c),expand(ds,N//5000)

g=3
B,R,state=units(g)
S=I(N*9//16)/(R-num(920));R=expand(R,N//1000000);G=root(num(960)*R,g)
K=I(64*N//10000);h=I(10024*N//10000);m=num(37);tau=num(843);zero=I(0)
def emit(*xs): print(*[y for x in xs for y in (x.l,x.h)])
def pricebox(v,w):
 f,e,z=[I(lo.l,hi.h) for lo,hi in zip(price(w),price(v))]
 r=expand(num(920)+(R-num(920))*z,N//1000000);e=expand((R-num(920))*e,N//1000000);f=expand(f,N//1000000)
 u=root(r/R,3)
 return [I(v,w),f,e,r,h*e*tau*S,*[R*G*powi(u,3-j) for j in range(3)]]
def household(i,x,y):
 b=I(x,y)
 c,ds,s=state(i,b);b,c,ds=mov(b,c,ds)
 ell=num(800+400*i);p=num(900-800*i)
 l=expand(state(1,s)[0])/expand(state(0,s)[0])
 l=I(max(l.l,N),l.h)
 H=powi(one+m*b,3)
 U=powi(one+m*ds/(one+m*b),3)
 V=one-tau*powi(c,3)/H
 assert 0<c.l<=c.h<6*N
 if not i and not x:
  assert y==N//1000
  lo=expand(state(0,I(0))[0]);hi=expand(state(1,I(0))[0])
  slack=one/powi(c,3)-num(960)*R*(num(900)/powi(lo,3)+num(100)/powi(hi,3))
  assert slack.l>9*N//100
 P=[]
 for J in [one,num(1380)]:
  w=one-p+p*powi(J,3)
  for k in range(1,4):
   def val(l):
    n=one-p+p*powi(l,k)*powi(J,4-k)
    den=root(powi(one-p+p*powi(l,3),k)*powi(w,4-k),3)
    return (n/den).l
   P.append(I(min(val(I(l.l)),val(I(l.h)))))
 return [b,c,ell,U,H,V,*P]
def edges(db):return [0,N//1000]+list(range(db*N//1000,20*N,db*N//1000))+list(range(20*N,40*N,db*N//250))+list(range(40*N,B,db*N//50))+[B]
def data(db=50,dv=10):
 grid=edges(db)
 steps=list(range(-56,0,dv))+list(range(0,343,dv))+[343]
 print(len(grid)-1,len(steps)-1)
 emit(K,h)
 for v,w in zip(steps,steps[1:]):emit(*pricebox(v*N//1000,w*N//1000))
 for i in (0,1):
  for x,y in zip(grid,grid[1:]):emit(*household(i,x,y))

def main():
 from pathlib import Path
 import tempfile,subprocess,contextlib,io
 from law import majorize
 assert __debug__ and N==10**14 and B==100*N
 # Stock interval, wage conversion and lower cut intercepts.
 assert Fr(944,1000)**16 < (Fr(11733,100000)*600/73)**25
 assert Fr(1343,1420)**16 > (Fr(11736,100000)*600/73)**25
 for a,b in [(800,783),(974,954),(990,969),(1035,1008)]:
  assert Fr(944,1000)**9*a**25>b**25
 buf=io.StringIO()
 with contextlib.redirect_stdout(buf):data()
 grid=edges(50)
 print("grid",*range(-56,0,10),*range(0,343,10),343)
 n=len(grid)-1
 with tempfile.TemporaryDirectory() as d:
  exe=Path(d)/'direct3'
  subprocess.run(['g++','-static','-O3','-std=c++17','-ftrapv',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
  rows=subprocess.check_output([str(exe)],input=buf.getvalue().encode()).splitlines()
 costs=[list(map(int,row.split())) for row in rows]
 assert len(costs)==2*n and all(len(row)==41 and min(row)>=0 for row in costs)
 vals=[majorize(3,grid,[list(z[:n]),list(z[n:])])/10**10 for z in zip(*costs)]
 mx=max(vals)
 print('Curvature 3 global cost',mx,float(mx),'bin',vals.index(mx))
 assert mx<Fr(99,100)
if __name__=='__main__':main()
