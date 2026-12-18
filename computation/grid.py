from finite3 import *
with open('grid3.csv','w') as o:
 print('model,q,center,negative,mu,shift,first,second,err1,err2,error_estimate',file=o)
 for M in models:
  a,b,c=[np.array(list(fd(M,h))) for h in [.02,.01,.005]]
  x=(4*b-a)/3;y=(4*c-b)/3; z=(16*y-x)/15
  for i,(f,n,m) in enumerate(z):
   q=i*.001
   s=q if M!='D' else q**3
   first=(-.03919193277 if M!='D' else 2.138582679)*s
   second=first+(.120187541+models[M][1]*.655325319 if M!='D' else -1.917673796)*s*s
   delta=m-z[0,2]
   print(M,q,f,n,m,delta,first,second,first-delta,second-delta,abs(y[i,2]-m),sep=',',file=o)
  o.flush()
