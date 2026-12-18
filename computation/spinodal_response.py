"""OPENBLAS_NUM_THREADS=1 python response.py > response.csv
Python 3, SciPy, NumPy. U=f^2-2f^3+t f^p. Radial regularity via singular S.
mu=mu0+t*c1+t^2*c2. psi(0)=1. Only the one-node branch is tracked.
"""
import numpy as np
from scipy.integrate import solve_bvp,simpson
from scipy.optimize import brentq
from functools import lru_cache
def solve(d,fun,bc,Y,P):
 S=np.diag([0,1-d]*(len(Y)//2))
 r=solve_bvp(fun,bc,x,Y,p=P,S=S,tol=tol,max_nodes=45000)
 assert r.success,(d,r.message)
 return r
def bc(a,b,p):return [a[1],a[3],b[0],b[2],a[2]-1]
def full(d,Y,m,t=0,p=4):
 def ode(r,y,z):
  f,g,u,v=y
  return np.array([g,2*f-6*f*f+t*p*f**(p-1),v,(2-12*f+t*p*(p-1)*f**(p-2)-z[0])*u])
 R=solve(d,ode,bc,Y,[m])
 f,g,u,v=R.sol(x)
 assert f.min()>-1e-7 and f[0]>.45 and 0<R.p[0]<2 and sum(np.diff(np.sign(u[abs(u)>1e-7]))!=0)==1
 return R
@lru_cache(None)
def base(d):
 if abs(d-3)<.101:
  f=1.4*np.exp(-.75*x*x);u=(1-x*x)*np.exp(-.8*x*x)
  return full(d,[f,np.gradient(f,x),u,np.gradient(u,x)],1.6)
 B=base(round(d+np.sign(3-d)*.2,9))
 return full(d,B.sol(x),B.p[0])
def calc(d,p,second=False):
 B=base(d);m=B.p[0]
 def ode(r,y,z):
  f,g,u,v=B.sol(r);h,k,w,l=y;V=2-12*f
  return np.array([k,V*h+p*f**(p-1),l,(V-m)*w+(p*(p-1)*f**(p-2)-12*h-z[0])*u])
 R=solve(d,ode,lambda a,b,z:[a[1],a[3],b[0],b[2],a[2]],np.zeros((4,len(x))),[0.])
 c=R.p[0]
 if not second:return c
 def ode2(r,y,z):
  f,g,u,v=B.sol(r);h,k,w,l=R.sol(r);j,k2,b,l2=y;V=2-12*f
  A=p*(p-1)*f**(p-2)
  return np.array([k2,V*j-6*h*h+A*h,l2,(V-m)*b+(A-12*h-c)*w+(p*(p-1)*(p-2)*f**(p-3)*h-12*j-z[0])*u])
 T=solve(d,ode2,lambda a,b,z:[a[1],a[3],b[0],b[2],a[2]],np.zeros((4,len(x))),[0.])
 s=np.linspace(0,1,32001);r=x[-1]*s**4;f,g,u,v=B.sol(r);h=R.sol(r)[0]
 weight=s**3*r**(d-1)*u*u
 avg=lambda z:simpson(weight*z,x=s)/simpson(weight,x=s)
 A=avg(p*(p-1)*f**(p-2));D=avg(-12*h)
 def check(t):return (full(d,B.sol(x),m,t,p).p[0]-m-t*c)/t**2
 step=min(.001,.01*max(abs(c),.1)/max(abs(T.p[0]),.01))
 print(x[-1],tol,d,p,m,A,D,c,T.p[0],step,check(step),check(step/2),sep=',',flush=True)
print('L,tol,d,p,mu0,direct,induced,c1,c2,step,forward_step,forward_half')
for L,tol in [(28,2e-6),(38,1e-7)]:
 x=np.linspace(0,L,16*L+1);base.cache_clear()
 for p in [4,5,6]:
  prev=None
  for d in [3.,3.2,3.4,3.6,3.8,4.,4.2,4.4,4.6,4.8,5.,2.8,2.6,2.4,2.2,2.,1.8,1.6,1.4,1.2,1.]:
   if d==2.8:prev=3.
   calc(d,p,True)
   if prev and calc(prev,p)*calc(d,p)<0:
    root=brentq(lambda a:calc(a,p),prev,d,xtol=1e-9)
    calc(root,p,True)
   prev=d
x=np.linspace(0,32,1025);tol=2e-9;base.cache_clear()
for p,d0 in [(4,3.163521),(5,2.060098),(6,1.524147)]:
 root=brentq(lambda a:calc(a,p),d0-.0001,d0+.0001,xtol=1e-11)
 calc(root,p,True)
 if p==4:calc(root,5,True)
