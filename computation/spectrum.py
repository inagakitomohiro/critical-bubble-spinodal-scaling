exec(open('radial.py').read().split("print('L,dx")[0])
print('d,mu_minus,mu_plus')
for d in range(1,6):
 vals=[]
 for dx in (.01,.005,.0025):
  L=32;N=round(L/dx);state.cache_clear()
  f,a,b,s,u,v,m=state(d)
  vals.append(eigh_tridiagonal(a,b,select='i',select_range=(0,1),eigvals_only=True,tol=1e-11))
 print(d,*((64*vals[2]-20*vals[1]+vals[0])/45),sep=',')
