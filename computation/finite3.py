"""Run OPENBLAS_NUM_THREADS=1 python finite3.py. SciPy, NumPy."""
import numpy as np, csv
from scipy.linalg import solve_banded,eigh_tridiagonal
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
models=dict(A=(1,0,0),B=(1,.35,1),C=(1,-.35,1),D=(0,0,1))
def pot(f,q,M):
 a,b,c=models[M]; A=a*q;B=b*q**2;C=c*q**3
 return (2*f-6*f*f+4*A*f**3+5*B*f**4+6*C*f**5,
 2-12*f+12*A*f*f+20*B*f**3+30*C*f**4,
 4*a*f**3+10*b*q*f**4+18*c*q*q*f**5,
 12*a*f*f+40*b*q*f**3+90*c*q*q*f**4,
 -12+24*A*f+60*B*f**2+120*C*f**3)
def direct(q,M,L=32,tol=1e-8):
 x=np.linspace(0,L,641)
 f=1.4*np.exp(-.75*x*x);u=(1-x*x)*np.exp(-.8*x*x)
 def ode(r,y,p):
  f,g,u,v,h,k,w,l=y
  F,V,T,A,B=pot(f,q,M)
  return np.array([g,F,v,(V-p[0])*u,k,V*h+T,l,(V-p[0])*w+(A+B*h-p[1])*u])
 R=solve_bvp(ode,lambda a,b,p:np.r_[a[1::2],b[::2],a[2]-1,a[6]],x,np.array([f,np.gradient(f,x),u,np.gradient(u,x),*[0*x]*4]),p=[1.6,0],tol=tol,S=np.diag([0,-2]*4),max_nodes=40000)
 assert R.success,(M,q,R.message)
 f,g,u=R.sol(x)[:3]
 assert min(f)>-1e-8 and f[0]>.55 and sum(np.diff(np.sign(u[abs(u)>1e-8]))!=0)==1
 return R.p
def fd(M,h,L=32):
 r=np.arange(1,round(L/h))*h
 b=np.full(len(r)-1,-h**-2)
 f=1.4*np.exp(-.75*r*r)
 for q in np.arange(201)/1000:
  for i in range(18):
   F,V,*_=pot(f,q,M)
   a=2/h**2+V
   g=solve_banded((1,1),np.array([np.r_[0,b],a,np.r_[b,0]]),r*(V*f-F))/r
   if np.max(abs(g-f))<5e-10:break
   f=g
  assert i<17 and min(f)>-1e-8 and f[0]>.5
  t=eigh_tridiagonal(a,b,select='i',select_range=(0,1),eigvals_only=True,tol=1e-11)
  assert t[0]<0<t[1]<2
  yield [f[0],*t]
if __name__=='__main__':
 with open('check3.csv','w') as out:
  print('model,q,mu,slope',file=out)
  for M in models:
   for q in [0,.001,.01,.025,.05,.075,.1,.125,.15,.175,.2]:
    print(M,q,*direct(q,M),sep=',',file=out,flush=True)
