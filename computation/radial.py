"""python radial.py > radial.csv. Cell-centred shell balance, outer Dirichlet.
Only numpy/scipy required. Set OPENBLAS_NUM_THREADS=1."""
import numpy as np
from scipy.linalg import solve_banded,eigh_tridiagonal
from scipy.optimize import brentq
from functools import lru_cache
def solve(a,b,y):
 return solve_banded((1,1),np.array([np.r_[0,b],a,np.r_[b,0]]),y)
@lru_cache(24)
def state(d):
 r=np.arange(N+1)*dx
 s=np.sqrt(np.diff(r**d)/d)
 e=r[1:]**(d-1)/dx
 a=2+(np.r_[0,e[:-1]]+e)/s**2;a[-1]+=e[-1]/s[-1]**2
 b=-e[:-1]/s[:-1]/s[1:]
 x=r[:-1]+dx/2
 if abs(d-3)<.126:f=1.4*np.exp(-.75*x*x)
 else:f=state(round(d+.25*np.sign(3-d),10))[0]
 for i in range(25):
  g=solve(a-12*f,b,-6*s*f*f)/s
  if max(abs(g-f))<2e-9:break
  f=g
 assert i<24 and min(f)>-1e-8 and f[0]>.49,(d,i,f[0])
 a=a-12*f
 m,u=eigh_tridiagonal(a,b,select='i',select_range=(1,1))
 m=m[0];u=u[:,0]
 assert 0<m<2
 v=solve(a,b,u*u/s)*s
 return f,a,b,s,u,v,m
def C(d,p):
 f,a,b,s,u,v,m=state(d)
 return p*((p-1)*np.dot(u*u,f**(p-2))+12*np.dot(v,f**(p-1)))
def second(d,p):
 f,a,b,s,u,v,m=state(d)
 h=solve(a,b,-s*p*f**(p-1))/s
 A=p*(p-1)*f**(p-2); W=A-12*h
 j=solve(a,b,s*(6*h*h-A*h))/s
 Z=p*(p-1)*(p-2)*f**(p-3)*h-12*j
 # Invert on the orthogonal complement, symmetric shift to avoid singularity
 y=(W-u.dot(W*u))*u
 def shift(t):
  w=solve(a-m+t,b,-y)
  return y.dot(w-u*u.dot(w))
 return (u*u).dot(Z)+(shift(.00001)+shift(-.00001))/2
print('L,dx,p,d,C,D,kind')
for L,dx in [(32,.02),(32,.01),(32,.005),(40,.0025)]:
 N=round(L/dx);state.cache_clear()
 for p,lo,hi in [(4,3,3.3),(5,2,2.2),(6,1.4,1.6),(7,1,1.4)]:
  root=brentq(lambda d:C(d,p),lo,hi,xtol=2e-10)
  print(L,dx,p,root,C(root,p),second(root,p),'zero',sep=',',flush=True)
 for d in np.linspace(1,5,81 if dx==.01 else 5):
  for p in range(4,21):print(L,dx,p,d,C(d,p),'','scan',sep=',')
