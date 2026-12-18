"""Quartic case. Run with OPENBLAS_NUM_THREADS=1 python spatial.py"""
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
a,b,c=[np.array(list(scan(h))) for h in [.02,.01,.005]]
r=pd.DataFrame((64*c-20*b+a)/45,columns=cols)
r['rms_over_xif']=np.sqrt(2*r.y2)
for k in cols+['rms_over_xif']:r[k+'_pct']=100*(r[k]/r[k][0]-1)
r['q']=np.arange(201)/1000
r.to_csv('observables.csv',index=False)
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
 if d==3 and L==32 and q in [0,.1,.2]:
  np.savetxt('density%d.csv'%round(q*100),np.c_[x,x*x*u*u][::5],delimiter=',',header='y,P')
 return [S*2*np.pi**(d/2)/gamma(d/2),m,1/np.sqrt(1-m/2),M,z,I(f**4)/S,dm,dm/m,dm/(2*(2-m)),2*I(x*x*u*w)/M,-R.sol(z)[6]/R.sol(z)[3]/z,np.sqrt(I(w*w)),I(u*w), (d-2)*I(.5*g*g)+d*I(f*f-2*f**3+q*f**4)]
with open('checks.csv','w') as o:
 print('d,q,L,neg_abs,neg_log,action,mu,loc_over_xif,y2,node,S_log,C4,mu_log,loc_log,y2_log,node_log,shape_speed,orthogonality,virial',file=o)
 for d in [3.,3.16352097591]:
  for L,tol in [(32,2e-8),(42,2e-9)]:
   for q in ([0,.05,.1,.15,.2,.2186062326] if d==3 else [0,.001,.002]):
    print(d,q,L,*coll(d,q,L,tol,True),*coll(d,q,L,tol),sep=',',file=o,flush=True)
