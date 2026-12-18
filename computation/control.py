from finite3 import *
models['E']=(1,0,1)
for M in 'ABCE':
 def cubic(h):
  return ((direct(h,M)[1]+direct(-h,M)[1])/2-direct(0,M)[1])/(3*h*h)
 # Local continuation only for negative q
 a=cubic(.004);b=cubic(.002)
 print(M,a,b,(4*b-a)/3,flush=True)
for q in [.025,.05,.075,.1,.15,.2]:
 print('E',q,*direct(q,'E'),flush=True)
