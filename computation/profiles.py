exec(open('collocation.py').read().split('x=np.linspace(0,32,1025)')[0])
from scipy.integrate import solve_ivp
from scipy.special import gamma
x=np.linspace(0,32,901);tol=1e-8
for d in range(1,6):
 b=base(d)
 r=np.linspace(0,32,16001)
 f,g,u,v=b.sol(r)
 S=2*np.pi**(d/2)/gamma(d/2)*simpson((.5*g*g+f*f-2*f**3)*r**(d-1),x=r)
 n=np.sqrt(simpson(u*u*r**(d-1),x=r))
 np.savetxt('profile%d.csv'%d,np.c_[r,f,u/n][::5],delimiter=',',header='y,f,psi')
 print(d,f[0],S,b.p[0],flush=True)
 for l in range(3 if d>1 else 1):
  def fun(t,y):return [y[1],-(d+2*l-1)/t*y[1]-12*b.sol(t)[0]*y[0]]
  for step in [.04,.02]:
   R=solve_ivp(fun,[1.e-7,32],[1,-12*f[0]*1.e-7/(d+2*l)],method='DOP853',rtol=1e-10,atol=1e-12,max_step=step,events=lambda t,y:y[0])
   print(l,step,R.t_events[0],R.y[0,-1],flush=True)
