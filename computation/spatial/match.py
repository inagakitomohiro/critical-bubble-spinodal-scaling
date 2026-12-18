"""Quartic case. Run with OPENBLAS_NUM_THREADS=1 python pair.py"""
import numpy as np,pandas as pd
from scipy.linalg import solve_banded,eigh_tridiagonal
from scipy.integrate import solve_bvp,simpson
from scipy.optimize import brentq
from scipy.special import gamma
def scan(h):
 y=np.arange(1,round(32/h))*h
 b=np.full(len(y)-1,-h**-2)
 f=1.4*np.exp(-.75*y*y)
 for q in np.arange(201)/1000:
  for i in range(18):
   F=2*f-6*f*f+4*q*f**3;V=2-12*f+12*q*f*f
   a=2/h**2+V
   g=solve_banded((1,1),np.array([np.r_[0,b],a,np.r_[b,0]]),y*(V*f-F))/y
   if np.max(abs(g-f))<5e-10:break
   f=g
  assert i<17 and min(f)>-1e-8 and f[0]>.5
  t,u=eigh_tridiagonal(a,b,select='i',select_range=(0,1),tol=1e-11)
  assert t[0]<0<t[1]<2
  w=u[:,1]*np.sign(u[0,1])
  if q==0:w0=w
  j=np.where(w<0)[0][0]
  node=y[j]-h*w[j]/(w[j]-w[j-1])
  yield [4*np.pi*h*sum(y*y*(f**3-q*f**4)),abs(t[0]),t[1],1/np.sqrt(1-t[1]/2),sum(y*y*w*w),node,w@w0]
cols='action neg_abs mu loc_over_xif y2 node overlap'.split()
def coll(d,q,L,tol,negative=False):
 x=np.linspace(0,L,int(L*24)+1)
 f=1.4*np.exp(-.75*x*x);u=np.exp(-1.3*x*x) if negative else (1-x*x)*np.exp(-.8*x*x)
 def ode(r,y,p):
  f,g,u,v,h,k,w,l=y
  V=2-12*f+12*q*f*f
  return np.array([g,2*f-6*f*f+4*q*f**3,v,(V-p[0])*u,k,V*h+4*f**3,l,(V-p[0])*w+(12*f*f+(-12+24*q*f)*h-p[1])*u])
 R=solve_bvp(ode,lambda a,b,p:np.r_[a[1::2],b[::2],a[2]-1,a[6]],x,np.array([f,np.gradient(f,x),u,np.gradient(u,x),*[0*x]*4]),p=[-4.7 if negative else 1.6,0],tol=tol,S=np.diag([0,1-d]*4),max_nodes=45000)
 assert R.success,R.message
 m,dm=R.p
 assert (m<0)==negative
 if negative:return abs(m),dm/m
 x=np.linspace(0,L,int(1000*L)+1)
 f,g,u,v,h,k,w,l=R.sol(x)
 I=lambda a:simpson(x**(d-1)*a,x=x)
 N=np.sqrt(I(u*u));u/=N;w/=N;w-=I(w*u)*u
 z=brentq(lambda x:R.sol(x)[2],.01,4)
 S=I(.5*g*g+f*f-2*f**3+q*f**4)
 M=I(x*x*u*u)
 return m,M,dm,x,x*x*u*u
rows=[]
for L,tol in [(32,2e-8),(42,2e-9)]:
 F=lambda q:coll(3.,q,L,tol)
 for i,q in enumerate([.05,0.]):
  a=F(q)
  t=brentq(lambda v:F(v)[0]-a[0],.13,.24,xtol=1e-12)
  b=F(t)
  rows.append([L,tol,q,t,a[0]/2,1/np.sqrt(1-a[0]/2),a[1],b[1],100*(b[1]/a[1]-1),b[2]])
  if L==42: np.savetxt('match%d.csv'%i,np.c_[a[3],a[4],b[4]][::5],delimiter=',')
  print(rows[-1],flush=True)
pd.DataFrame(rows,columns='L tol q1 q2 ratio length M1 M2 increase slope'.split()).to_csv('matches.csv',index=False)
